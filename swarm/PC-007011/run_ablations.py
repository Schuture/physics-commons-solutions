#!/usr/bin/env python3
"""
Post-processing ablations, uncertainty quantification, and convergence
diagnostics on saved pb_arrays_{shape}.npz and pb_results_{shape}.json
(plus optional pb_nonzero_arrays_{shape}.npz).

PRIMARY PRIOR: flat f_NL prior (P_prior^{-1}[0,0] = 0), with Andrews et al.
(2026) Gaussian f_NL prior (N(0, 100^2) local, N(0, 1000^2) equilateral)
included as an explicit ablation reporting signal recovery R = 1 - sig^2/sig_p^2.

Produces ablations_{shape}.json covering:
1. Full P+B covariance (incl. Sigma_PB & non-Gaussian PP,BB) vs block-diagonal
   (no Sigma_PB) vs diagonal Gaussian covariance, under flat f_NL prior.
2. Composite-operator extensions P+B+OC (whitened pinv) and P+B+OC2.
3. Prior & marginalization ablations (Andrews+2026 Gaussian f_NL prior with R_rec,
   fixed P_eps, fixed b2/bK2, unmarginalized CR bound).
4. Paired-seed vs unpaired control-variate variance-reduction factor.
5. Exact linear-recovery check under flat f_NL prior (machine precision) and
   Andrews+2026 Gaussian prior (exact shrinkage R_rec).
6. Covariance sample-size convergence (n_cov = 240..1000) under flat f_NL prior.
7. Mock sample-size convergence (n_mock = 32, 64, 96, 128) & joint (mock + cov)
   bootstrap uncertainty on matched-vs-asymmetric cutoff gains.
8. Fine bias-threshold sweep tau in [0.15, 0.50] for flat & Gaussian f_NL priors.

Usage:
  OMP_NUM_THREADS=1 python3 run_ablations.py
"""
import json
import math
import os
import numpy as np


def eval_fisher(derivs, C, prior_std, idx, dm=None, use_pinv=False):
    """Correlation-whitened Fisher/GLS evaluation; supports flat priors (prior_std >= 1e11 or inf)."""
    C_sub = C[np.ix_(idx, idx)]
    sd = np.sqrt(np.maximum(np.diag(C_sub), 1e-300))
    R = C_sub / np.outer(sd, sd)
    Ri = np.linalg.pinv(R, rcond=1e-10) if use_pinv else np.linalg.inv(R)
    D_w = derivs[:, idx] / sd[None, :]
    pinv_diag = np.array([0.0 if (not np.isfinite(s) or s > 1e11) else 1.0 / (s**2) for s in prior_std])
    Pinv = np.diag(pinv_diag)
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
    nP = len(k_P_c); nB = len(tris)
    n_cov = res["n_cov"]
    n_mock = arr["diff_gb3_poiss"].shape[0]

    sp_gauss = 100.0 if shape == "local" else 1000.0
    prior_flat = np.array([1e12, 1e12, 3.0, 3.0, 5.0, 1e12], dtype=float)
    prior_gauss = np.array([sp_gauss, 1e12, 3.0, 3.0, 5.0, 1e12], dtype=float)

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

    # 1. Exact linear-recovery sanity check (flat prior = 100%, Gauss prior = R_rec)
    inj = 50.0 if shape == "local" else 500.0
    idx_chk = get_idx(0.14, 0.14)
    hf_chk = (n_cov - 1.0) / (n_cov - len(idx_chk) - 2.0)
    _, b_rec_flat = eval_fisher(derivs, C_emp * hf_chk, prior_flat, idx_chk, dm=inj * derivs[0])
    inj_err_flat = abs(b_rec_flat[0] - inj) / inj
    sg_chk, b_rec_gauss = eval_fisher(derivs, C_emp * hf_chk, prior_gauss, idx_chk, dm=inj * derivs[0])
    R_chk = 1.0 - (sg_chk / sp_gauss)**2
    inj_gauss_rec_frac = float(b_rec_gauss[0] / inj)

    # 2. Covariance, OC, and prior/marginalization ablations (PRIMARY = flat f_NL prior)
    C_nc = C_emp.copy()
    C_nc[:nP, nP:nP+nB] = 0.0
    C_nc[nP:nP+nB, :nP] = 0.0
    cov_ablation = {}
    for (kP, kB) in [(0.08, 0.08), (0.10, 0.10), (0.14, 0.14), (0.18, 0.18), (0.20, 0.08), (0.20, 0.10), (0.20, 0.12)]:
        idx = get_idx(kP, kB)
        hf = (n_cov - 1.0) / (n_cov - len(idx) - 2.0)
        dm_gb3 = np.mean(arr["diff_gb3"], axis=0)
        sf, bf = eval_fisher(derivs, C_emp * hf, prior_flat, idx, dm_gb3)
        sn, bn = eval_fisher(derivs, C_nc * hf, prior_flat, idx, dm_gb3)
        sg, bg = eval_fisher(derivs, C_gauss, prior_flat, idx, dm_gb3)

        idx_oc = get_idx(kP, kB, min(kB, 0.14))
        hf_oc = (n_cov - 1.0) / (n_cov - len(idx_oc) - 2.0)
        so, bo = eval_fisher(derivs, C_emp * hf_oc, prior_flat, idx_oc, dm_gb3, use_pinv=True)

        idx_oc2 = get_idx(kP, kB, min(kB, 0.14), oc2_only=True)
        hf_oc2 = (n_cov - 1.0) / (n_cov - len(idx_oc2) - 2.0)
        so2, bo2 = eval_fisher(derivs, C_emp * hf_oc2, prior_flat, idx_oc2, dm_gb3)

        # Andrews+2026 Gaussian f_NL prior ablation
        s_gprior, b_gprior = eval_fisher(derivs, C_emp * hf, prior_gauss, idx, dm_gb3)
        R_gprior = 1.0 - (s_gprior / sp_gauss)**2

        # Fixed P_eps (noise known), flat f_NL prior
        p_fix_pe = prior_flat.copy(); p_fix_pe[5] = 1e-6
        s_fpe, _ = eval_fisher(derivs, C_emp * hf, p_fix_pe, idx)
        # Fixed b2, bK2, flat f_NL prior
        p_fix_b2 = prior_flat.copy(); p_fix_b2[2] = 1e-6; p_fix_b2[3] = 1e-6
        s_fb2, _ = eval_fisher(derivs, C_emp * hf, p_fix_b2, idx)
        # Unmarginalized CR bound, flat f_NL prior
        p_unm = np.array([1e12, 1e-6, 1e-6, 1e-6, 1e-6, 1e-6])
        s_unm, _ = eval_fisher(derivs, C_emp * hf, p_unm, idx)

        # P-only at kP (flat f_NL prior)
        idx_p = get_idx(kP)
        hf_p = (n_cov - 1.0) / (n_cov - len(idx_p) - 2.0)
        s_p, b_p = eval_fisher(derivs, C_emp * hf_p, prior_flat, idx_p, dm_gb3)

        cov_ablation[f"{kP:.2f}_{kB:.2f}"] = {
            "P_only_sig": s_p, "P_only_gb3_bs": float(b_p[0] / s_p),
            "PB_full_sig": sf, "PB_full_gb3_bs": float(bf[0] / sf),
            "PB_no_cross_sig": sn, "PB_no_cross_gb3_bs": float(bn[0] / sn),
            "PB_gauss_sig": sg, "PB_gauss_gb3_bs": float(bg[0] / sg),
            "PBOC_sig": so, "PBOC_gb3_bs": float(bo[0] / so),
            "PBOC2_sig": so2, "PBOC2_gb3_bs": float(bo2[0] / so2),
            "PB_gauss_fnl_prior_sig": s_gprior,
            "PB_gauss_fnl_prior_gb3_bs": float(b_gprior[0] / s_gprior),
            "PB_gauss_fnl_prior_R_rec": float(R_gprior),
            "PB_fixed_Peps_sig": s_fpe,
            "PB_fixed_b2K2_sig": s_fb2,
            "PB_unmarg_sig": s_unm,
        }

    # 3. Covariance sample-size convergence (flat f_NL prior)
    ncov_conv = {}
    V_cov = arr["V_cov"]
    for k_pair in [(0.10, 0.10), (0.14, 0.14), (0.18, 0.18), (0.20, 0.10)]:
        idx = get_idx(*k_pair)
        row = {}
        for nc in [240, 360, 480, 640, 800, 1000]:
            if nc <= V_cov.shape[0] and nc > len(idx) + 5:
                Cn = np.cov(V_cov[:nc], rowvar=False)
                hfn = (nc - 1.0) / (nc - len(idx) - 2.0)
                sn, _ = eval_fisher(derivs, Cn * hfn, prior_flat, idx)
                sr, _ = eval_fisher(derivs, Cn, prior_flat, idx)
                row[str(nc)] = {"sig_hartlap": sn, "sig_raw": sr}
        ncov_conv[f"{k_pair[0]:.2f}_{k_pair[1]:.2f}"] = row

    # 4. Control-variate variance-reduction factor (flat f_NL prior)
    idx_14 = get_idx(0.14, 0.14)
    hf_14 = (n_cov - 1.0) / (n_cov - len(idx_14) - 2.0)
    Cs14 = (C_emp * hf_14)[np.ix_(idx_14, idx_14)]
    sd14 = np.sqrt(np.maximum(np.diag(Cs14), 1e-300))
    Ri14 = np.linalg.inv(Cs14 / np.outer(sd14, sd14))
    Dw14 = derivs[:, idx_14] / sd14[None, :]
    Pinv_f = np.diag([0.0, 0.0, 1/9.0, 1/9.0, 1/25.0, 0.0])
    Hi14 = np.linalg.inv(Dw14 @ Ri14 @ Dw14.T + Pinv_f)
    b_null = (Hi14 @ (Dw14 @ (Ri14 @ (arr["diff_null"][:, idx_14] / sd14).T)))[0]
    b_grav = (Hi14 @ (Dw14 @ (Ri14 @ (arr["diff_grav"][:, idx_14] / sd14).T)))[0]
    cv_gain = float(np.var(b_null, ddof=1) / np.var(b_grav, ddof=1))

    # 5. Mock sample-size convergence (n_mock = 32, 64, 96, 128) & fine threshold sweep
    kP_grid = res["kP_grid"]; kB_grid = res["kB_grid"]
    cuts_meta = []
    for kP in kP_grid:
        for kB in kB_grid:
            if kB <= kP + 1e-6:
                idx = get_idx(kP, kB)
                if n_cov > len(idx) + 5:
                    cuts_meta.append((f"{kP:.2f}_{kB:.2f}", abs(kP - kB) < 1e-9, idx))

    def precompute_cut_arrays(C_mat, nc_eff, prior_std, diff_mat):
        pinv = np.diag([0.0 if (not np.isfinite(s) or s > 1e11) else 1.0 / (s**2) for s in prior_std])
        sigs = np.empty(len(cuts_meta))
        B_mat = np.empty((len(cuts_meta), diff_mat.shape[0]))
        for ci, (_, _, idx) in enumerate(cuts_meta):
            hf = (nc_eff - 1.0) / (nc_eff - len(idx) - 2.0)
            Cs = (C_mat * hf)[np.ix_(idx, idx)]
            sd = np.sqrt(np.maximum(np.diag(Cs), 1e-300))
            Ri = np.linalg.inv(Cs / np.outer(sd, sd))
            Dw = derivs[:, idx] / sd[None, :]
            Hi = np.linalg.inv(Dw @ Ri @ Dw.T + pinv)
            sigs[ci] = math.sqrt(max(Hi[0, 0], 0.0))
            B_mat[ci] = (Hi @ (Dw @ (Ri @ (diff_mat[:, idx] / sd).T)))[0]
        return sigs, B_mat

    is_eq = np.array([m[1] for m in cuts_meta])
    cut_keys = [m[0] for m in cuts_meta]

    # Fine threshold sweep (0.15 to 0.50 in steps of 0.01) for gb3_poiss & gb3 under flat & gauss priors
    fine_thresholds = [round(0.15 + 0.01 * i, 2) for i in range(36)]
    fine_sweep = {}
    for pname, pr in [("flat", prior_flat), ("gauss", prior_gauss)]:
        fine_sweep[pname] = {}
        for mt in ["gb3_poiss", "gb3"]:
            sigs, B_mat = precompute_cut_arrays(C_emp, n_cov, pr, arr[f"diff_{mt}"])
            bs_mean = np.mean(B_mat, axis=1) / sigs
            rows = []
            for thr in fine_thresholds:
                vas = np.abs(bs_mean) <= thr
                veq = vas & is_eq
                if np.any(vas) and np.any(veq):
                    ias = int(np.argmin(np.where(vas, sigs, np.inf)))
                    ieq = int(np.argmin(np.where(veq, sigs, np.inf)))
                    rows.append({
                        "thr": thr,
                        "matched": cut_keys[ieq].split("_")[0], "matched_sig": float(sigs[ieq]), "matched_bs": float(bs_mean[ieq]),
                        "asym": cut_keys[ias], "asym_sig": float(sigs[ias]), "asym_bs": float(bs_mean[ias]),
                        "ratio": float(sigs[ieq] / sigs[ias]),
                    })
            fine_sweep[pname][mt] = rows

    # Mock sample-size prefix convergence (32, 64, 96, 128) on gb3_poiss (flat prior)
    sigs_f, B_poiss_f = precompute_cut_arrays(C_emp, n_cov, prior_flat, arr["diff_gb3_poiss"])
    nmock_conv = {}
    rng_nm = np.random.default_rng(77700 + (0 if shape == "local" else 1))
    for nm in [32, 64, 96, 128]:
        if nm <= n_mock:
            B_sub = B_poiss_f[:, :nm]
            bs_m = np.mean(B_sub, axis=1) / sigs_f
            bs_se = np.std(B_sub, axis=1, ddof=1) / (math.sqrt(nm) * sigs_f)
            vas = np.abs(bs_m) <= 0.25; veq = vas & is_eq
            ias = int(np.argmin(np.where(vas, sigs_f, np.inf)))
            ieq = int(np.argmin(np.where(veq, sigs_f, np.inf)))
            # Bootstrap over nm prefix (2000 draws)
            ii = rng_nm.integers(0, nm, size=(2000, nm))
            bs_b = (B_sub[:, ii].mean(axis=2).T) / sigs_f[None, :]
            va_b = np.abs(bs_b) <= 0.25; ve_b = va_b & is_eq[None, :]
            sa_b = np.where(va_b, sigs_f[None, :], np.inf)
            se_b = np.where(ve_b, sigs_f[None, :], np.inf)
            ia_b = np.argmin(sa_b, axis=1); ie_b = np.argmin(se_b, axis=1)
            ok = np.isfinite(sa_b[np.arange(2000), ia_b]) & np.isfinite(se_b[np.arange(2000), ie_b])
            rats = se_b[ok, ie_b[ok]] / sa_b[ok, ia_b[ok]]
            q = np.percentile(rats, [5, 16, 50, 84, 95])
            nmock_conv[str(nm)] = {
                "matched": cut_keys[ieq].split("_")[0], "matched_sig": float(sigs_f[ieq]),
                "matched_bs": float(bs_m[ieq]), "matched_bs_se": float(bs_se[ieq]),
                "asym": cut_keys[ias], "asym_sig": float(sigs_f[ias]),
                "asym_bs": float(bs_m[ias]), "asym_bs_se": float(bs_se[ias]),
                "ratio": float(sigs_f[ieq] / sigs_f[ias]),
                "boot_q05": float(q[0]), "boot_q16": float(q[1]), "boot_med": float(q[2]),
                "boot_q84": float(q[3]), "boot_q95": float(q[4]),
            }

    # 6. Joint (mock + covariance) bootstrap on gb3_poiss (flat prior, 400 draws)
    n_jboot = 400
    rng_jb = np.random.default_rng(88800 + (0 if shape == "local" else 1))
    jb_rats = []
    jb_pairs = {}
    diff_poiss = arr["diff_gb3_poiss"]
    # To stay fast (<5s), restrict to relevant active cuts kB in [0.06..0.14], kP in [kB, 0.16, 0.18, 0.20]
    active_meta = [m for m in cuts_meta if float(m[0].split("_")[1]) <= 0.145 and (m[1] or float(m[0].split("_")[0]) >= 0.14)]
    act_is_eq = np.array([m[1] for m in active_meta])
    act_keys = [m[0] for m in active_meta]
    for _ in range(n_jboot):
        ic = rng_jb.integers(0, n_cov, size=n_cov)
        im = rng_jb.integers(0, n_mock, size=n_mock)
        C_b = np.cov(V_cov[ic], rowvar=False)
        dm_b = np.mean(diff_poiss[im], axis=0)
        s_b = np.empty(len(active_meta))
        bs_b = np.empty(len(active_meta))
        for ci, (_, _, idx) in enumerate(active_meta):
            hf = (n_cov - 1.0) / (n_cov - len(idx) - 2.0)
            sig_c, bv_c = eval_fisher(derivs, C_b * hf, prior_flat, idx, dm_b)
            s_b[ci] = sig_c
            bs_b[ci] = bv_c[0] / sig_c
        va = np.abs(bs_b) <= 0.25; ve = va & act_is_eq
        if np.any(va) and np.any(ve):
            ia = int(np.argmin(np.where(va, s_b, np.inf)))
            ie = int(np.argmin(np.where(ve, s_b, np.inf)))
            jb_rats.append(float(s_b[ie] / s_b[ia]))
            pk = f"eq={act_keys[ie].split('_')[0]}|as={act_keys[ia]}"
            jb_pairs[pk] = jb_pairs.get(pk, 0) + 1
    jb_rats = np.array(jb_rats)
    jq = np.percentile(jb_rats, [5, 16, 50, 84, 95])
    joint_boot = {
        "n_boot": int(len(jb_rats)),
        "mean": float(np.mean(jb_rats)), "std": float(np.std(jb_rats, ddof=1)),
        "q05": float(jq[0]), "q16": float(jq[1]), "median": float(jq[2]), "q84": float(jq[3]), "q95": float(jq[4]),
        "top_cut_pairs": [{"pair": p, "frac": c / float(len(jb_rats))} for p, c in sorted(jb_pairs.items(), key=lambda x: -x[1])[:6]],
    }

    # 7. Weak-prior width sweep & monotone-prefix vs unconstrained cut-selection verification
    weak_prior_sweep = {}
    sp_list = ([100.0, 200.0, 300.0, 500.0, 1000.0, 1e12] if shape == "local"
               else [1000.0, 2000.0, 3000.0, 5000.0, 10000.0, 1e12])
    f_ref_test = 50.0 if shape == "local" else 500.0
    for sp in sp_list:
        pr_w = prior_flat.copy(); pr_w[0] = sp
        sigs_w, B_w = precompute_cut_arrays(C_emp, n_cov, pr_w, arr["diff_gb3_poiss"])
        bs_w = np.mean(B_w, axis=1) / sigs_w
        vas = np.abs(bs_w) <= 0.25; veq = vas & is_eq
        ias = int(np.argmin(np.where(vas, sigs_w, np.inf)))
        ieq = int(np.argmin(np.where(veq, sigs_w, np.inf)))
        R_eq = 1.0 if sp > 1e11 else max(1.0 - (sigs_w[ieq] / sp)**2, 0.0)
        R_as = 1.0 if sp > 1e11 else max(1.0 - (sigs_w[ias] / sp)**2, 0.0)
        # Analytic prior-pull bias in sigma_post at f_NL = f_ref_test: -(1-R)*f_ref / sig_post
        pb_eq = 0.0 if sp > 1e11 else -(sigs_w[ieq] / (sp**2)) * f_ref_test
        pb_as = 0.0 if sp > 1e11 else -(sigs_w[ias] / (sp**2)) * f_ref_test
        lbl = "flat" if sp > 1e11 else f"{int(sp)}"
        weak_prior_sweep[lbl] = {
            "matched": cut_keys[ieq].split("_")[0], "matched_sig": float(sigs_w[ieq]), "matched_R": float(R_eq),
            "matched_prior_pull_bs_at_fref": float(pb_eq),
            "asym": cut_keys[ias], "asym_sig": float(sigs_w[ias]), "asym_R": float(R_as),
            "asym_prior_pull_bs_at_fref": float(pb_as),
            "ratio": float(sigs_w[ieq] / sigs_w[ias]),
        }

    # Check monotone-prefix cut selection vs unconstrained on gb3_poiss (flat prior, tau=0.25)
    bs_f_mean = np.mean(B_poiss_f, axis=1) / sigs_f
    cut_map = {k: (float(sigs_f[i]), float(bs_f_mean[i])) for i, k in enumerate(cut_keys)}
    mono_eq = None
    for k in kB_grid:
        if abs(cut_map[f"{k:.2f}_{k:.2f}"][1]) <= 0.25:
            mono_eq = f"{k:.2f}"
        else:
            break
    # Monotone asymmetric: largest kB prefix valid at each kP
    best_mono_as = None
    for kP in kP_grid:
        for kB in kB_grid:
            if kB > kP + 1e-6:
                break
            key = f"{kP:.2f}_{kB:.2f}"
            if key in cut_map and abs(cut_map[key][1]) <= 0.25:
                if best_mono_as is None or cut_map[key][0] < best_mono_as[1]:
                    best_mono_as = (key, cut_map[key][0])
            else:
                break
    vas_u = np.abs(bs_f_mean) <= 0.25; veq_u = vas_u & is_eq
    uncon_eq = cut_keys[int(np.argmin(np.where(veq_u, sigs_f, np.inf)))].split("_")[0]
    uncon_as = cut_keys[int(np.argmin(np.where(vas_u, sigs_f, np.inf)))]
    monotone_prefix_check = {
        "monotone_matched": mono_eq, "unconstrained_matched": uncon_eq,
        "monotone_asym": best_mono_as[0] if best_mono_as else None, "unconstrained_asym": uncon_as,
        "identical": (mono_eq == uncon_eq) and ((best_mono_as[0] if best_mono_as else None) == uncon_as),
    }

    out = {
        "shape": shape,
        "primary_fnl_prior": "flat",
        "inj_check_rel_err_flat": float(inj_err_flat),
        "inj_check_gauss_rec_frac": inj_gauss_rec_frac,
        "inj_check_gauss_analytic_R": float(R_chk),
        "control_variate_var_reduction_k014": cv_gain,
        "cov_and_prior_ablation": cov_ablation,
        "ncov_convergence": ncov_conv,
        "nmock_convergence_gb3_poiss": nmock_conv,
        "joint_mock_cov_bootstrap_gb3_poiss_025": joint_boot,
        "fine_threshold_sweep": fine_sweep,
        "weak_prior_width_sweep": weak_prior_sweep,
        "monotone_prefix_check_gb3_poiss_025": monotone_prefix_check,
    }
    out_path = os.path.join(in_dir, f"ablations_{shape}.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)

    print(f"=== ABLATIONS [{shape.upper()}] (flat inj_err={inj_err_flat:.2e}, gauss R={inj_gauss_rec_frac:.3f}/{R_chk:.3f}, CV_gain={cv_gain:.1f}x) ===")
    for k, v in cov_ablation.items():
        print(f"  ({k}): P={v['P_only_sig']:.1f} | PB={v['PB_full_sig']:.1f} (gb3={v['PB_full_gb3_bs']:+.3f}) "
              f"| noX={v['PB_no_cross_sig']:.1f} | G={v['PB_gauss_sig']:.1f} | OC2={v['PBOC2_sig']:.1f}({v['PBOC2_gb3_bs']:+.2f}) "
              f"| Gprior={v['PB_gauss_fnl_prior_sig']:.1f}(R={v['PB_gauss_fnl_prior_R_rec']:.2f}) | unm={v['PB_unmarg_sig']:.1f}")
    print(f"  Joint (mock+cov) boot gb3_poiss @ 0.25: med={joint_boot['median']:.3f}, 68%=[{joint_boot['q16']:.3f},{joint_boot['q84']:.3f}], 90%=[{joint_boot['q05']:.3f},{joint_boot['q95']:.3f}]")
    return out


if __name__ == "__main__":
    for sh in ["local", "equilateral"]:
        if os.path.exists(f"pb_arrays_{sh}.npz"):
            analyze_shape(sh)
