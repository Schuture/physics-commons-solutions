#!/usr/bin/env python3
"""
Post-processing ablations, stochastic-bispectrum prior sensitivity sweeps,
uncertainty quantification, and convergence diagnostics on saved
pb_arrays_{shape}.npz, pb_nonzero_arrays_{shape}.npz, and
pb_nonzero_neg_arrays_{shape}.npz.

PRIMARY MODEL (8 parameters):
  theta = [f_NL, b1L, b2L, bK2L, b_nab, ln_Peps, A_shot0, B_shot],
  with B_stoch(k1,k2,k3) = A_shot0 / nbar^2 + B_shot * (P_det(k1)+P_det(k2)+P_det(k3)) / nbar,
  flat priors on f_NL, b1L, ln_Peps, A_shot0, B_shot, and Andrews+2026 priors
  on b2L, bK2L ~ N(b_fid, 3^2), b_nab ~ N(0, 5^2).

Produces ablations_{shape}.json covering:
1. Full P+B covariance vs no-cross vs Gaussian covariance, P+B+OC / P+B+OC2,
   6-param no-B_stoch comparison, Andrews+2026 Gaussian f_NL prior (with R_rec),
   fixed P_eps, fixed b2/bK2, and unmarginalized CR bound.
2. Exact linear-recovery check (8-param flat = 100%, Gauss = R_rec).
3. Covariance sample-size convergence (n_cov = 240..1000) under 8-param model.
4. Mock sample-size convergence (n_mock = 32..128) & joint (mock + cov)
   bootstrap uncertainty (both unconstrained & monotone-prefix).
5. Fine bias-threshold sweep tau in [0.15, 0.50] for 8-param flat vs 6-param.
6. Informative prior sweep on (A_shot0, B_shot):
   - Poisson-centered EFT priors N(1, sig_c^2) for sig_c in {fixed, 0.1..10, flat}
   - Zero-centered diagnostic priors N(0, sig_c^2) bridging 6-param -> 8-param
   across f_NL=0, f_NL=+50/+500, and f_NL=-50/-500 suites, with bootstrap CIs.
7. Stochastic template robustness check (P_det vs P_tot vs b1E^2 P_lin vs +dP_shot/dtheta).

Usage:
  OMP_NUM_THREADS=1 python3 run_ablations.py
"""
import json
import math
import os
import numpy as np

from sim_fastpm import Cosmology
from run_pb_analysis import build_bstoch_templates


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


def select_cuts(cut_map, kP_grid, kB_grid, thr):
    """Return both unconstrained and monotone-prefix optimal (matched, asym, ratio)."""
    veq = [(k, cut_map[f"{k:.2f}_{k:.2f}"]) for k in kB_grid
           if f"{k:.2f}_{k:.2f}" in cut_map and abs(cut_map[f"{k:.2f}_{k:.2f}"][1]) <= thr]
    vas = [(key, val) for key, val in cut_map.items() if abs(val[1]) <= thr]
    beq = min(veq, key=lambda x: x[1][0]) if veq else None
    bas = min(vas, key=lambda x: x[1][0]) if vas else None

    meq = None
    mcands = []
    for k in kB_grid:
        kk = f"{k:.2f}_{k:.2f}"
        if kk in cut_map and abs(cut_map[kk][1]) <= thr:
            meq = (k, cut_map[kk])
            mcands.append((kk, cut_map[kk]))
        else:
            break
    for kP in kP_grid:
        for kB in kB_grid:
            if kB > kP + 1e-6:
                break
            kk = f"{kP:.2f}_{kB:.2f}"
            if kk in cut_map and abs(cut_map[kk][1]) <= thr:
                mcands.append((kk, cut_map[kk]))
            else:
                break
    mas = min(mcands, key=lambda x: x[1][0]) if mcands else None

    return {
        "matched": f"{beq[0]:.2f}" if beq else None,
        "matched_sig": float(beq[1][0]) if beq else None,
        "matched_bs": float(beq[1][1]) if beq else None,
        "asym": bas[0] if bas else None,
        "asym_sig": float(bas[1][0]) if bas else None,
        "asym_bs": float(bas[1][1]) if bas else None,
        "ratio": float(beq[1][0] / bas[1][0]) if (beq and bas) else None,
        "mono_matched": f"{meq[0]:.2f}" if meq else None,
        "mono_matched_sig": float(meq[1][0]) if meq else None,
        "mono_matched_bs": float(meq[1][1]) if meq else None,
        "mono_asym": mas[0] if mas else None,
        "mono_asym_sig": float(mas[1][0]) if mas else None,
        "mono_asym_bs": float(mas[1][1]) if mas else None,
        "mono_ratio": float(meq[1][0] / mas[1][0]) if (meq and mas) else None,
    }


def run_bstoch_prior_sweep_for_suite(npz_path, json_path, n_boot=2000, seed_off=0):
    """Sweep Poisson-centered N(1, sig_c^2) and zero-centered N(0, sig_c^2) priors on (A_shot0, B_shot)."""
    arr = np.load(npz_path)
    res = json.load(open(json_path))
    derivs6 = arr["derivs"]
    C_emp = arr["C_emp"]
    k_P_c = arr["k_P_c"]; k_B_c = arr["k_B_c"]; tris = arr["tris"]
    nP = len(k_P_c); n_tot = derivs6.shape[1]
    n_cov = res["n_cov"]; nbar = res["nbar"]
    mu = arr["mu_model"] if "mu_model" in arr else arr["mu_model_true"]
    kP_grid = res["kP_grid"]; kB_grid = res["kB_grid"]
    t_A0, t_B1 = build_bstoch_templates(mu, nbar, k_P_c, k_B_c, tris, n_tot, mode="P_det")
    B_poiss_th = t_A0 + t_B1
    D8 = np.vstack([derivs6, t_A0[None, :], t_B1[None, :]])

    cuts_meta = []
    for kP in kP_grid:
        for kB in kB_grid:
            if kB <= kP + 1e-6:
                idx = np.array([b for b in range(nP) if k_P_c[b] <= kP + 1e-6]
                               + [nP + ti for ti, (i, j, l) in enumerate(tris) if k_B_c[l] <= kB + 1e-6], dtype=int)
                if n_cov > len(idx) + 5:
                    cuts_meta.append((f"{kP:.2f}_{kB:.2f}", abs(kP - kB) < 1e-9, idx))
    cut_keys = [m[0] for m in cuts_meta]
    is_eq = np.array([m[1] for m in cuts_meta])

    diff_raw = arr["diff_gb3_poiss"]
    n_mock = diff_raw.shape[0]
    rng = np.random.default_rng(424200 + seed_off)
    ii = rng.integers(0, n_mock, size=(n_boot, n_mock))

    sig_c_grid = [0.0, 0.1, 0.2, 0.3, 0.5, 1.0, 2.0, 5.0, 10.0, 1e12]
    out = {}
    for mode in ["poisson_centered_1_1", "zero_centered_0_0"]:
        diff_use = (diff_raw - B_poiss_th[None, :]) if mode == "poisson_centered_1_1" else diff_raw
        rows = {}
        for sc in sig_c_grid:
            lbl = "fixed" if sc == 0.0 else ("flat" if sc > 1e11 else f"{sc:g}")
            if sc == 0.0:
                D_u = derivs6
                pr_u = np.array([1e12, 1e12, 3.0, 3.0, 5.0, 1e12])
            else:
                D_u = D8
                pr_u = np.array([1e12, 1e12, 3.0, 3.0, 5.0, 1e12, sc, sc])
            pinv = np.diag([0.0 if s > 1e11 else 1.0 / (s**2) for s in pr_u])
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
                B_mat[ci] = (Hi @ (Dw @ (Ri @ (diff_use[:, idx] / sd).T)))[0]
            bs_m = np.mean(B_mat, axis=1) / sigs
            cmap = {k: (float(sigs[i]), float(bs_m[i])) for i, k in enumerate(cut_keys)}
            sel = select_cuts(cmap, kP_grid, kB_grid, 0.25)

            # Bootstrap unconstrained ratio at tau = 0.25
            bs_b = (B_mat[:, ii].mean(axis=2).T) / sigs[None, :]
            va = np.abs(bs_b) <= 0.25; ve = va & is_eq[None, :]
            sa = np.where(va, sigs[None, :], np.inf); se = np.where(ve, sigs[None, :], np.inf)
            ia = np.argmin(sa, axis=1); ie = np.argmin(se, axis=1)
            ok = np.isfinite(sa[np.arange(n_boot), ia]) & np.isfinite(se[np.arange(n_boot), ie])
            rats = se[ok, ie[ok]] / sa[ok, ia[ok]]
            q = np.percentile(rats, [5, 16, 50, 84, 95])
            sel.update({
                "boot_q05": float(q[0]), "boot_q16": float(q[1]), "boot_med": float(q[2]),
                "boot_q84": float(q[3]), "boot_q95": float(q[4]),
            })
            rows[lbl] = sel
        out[mode] = rows
    out["bstoch_2d_grid"] = {}
    pairs_2d = [
        ("0", "0", 0.0, 0.0),
        ("flat", "0", 1e12, 0.0),
        ("0", "flat", 0.0, 1e12),
        ("flat", "flat", 1e12, 1e12),
        ("1", "flat", 1.0, 1e12),
        ("flat", "1", 1e12, 1.0),
        ("5", "1", 5.0, 1.0),
        ("1", "5", 1.0, 5.0),
    ]
    for mode in ["poisson_centered_1_1", "zero_centered_0_0"]:
        diff_use = (diff_raw - B_poiss_th[None, :]) if mode == "poisson_centered_1_1" else diff_raw
        dm_use = np.mean(diff_use, axis=0)
        mrows = {}
        for lA, lB, sA, sB in pairs_2d:
            cols = [0, 1, 2, 3, 4, 5]
            pr = [1e12, 1e12, 3.0, 3.0, 5.0, 1e12]
            if sA > 0.0:
                cols.append(6); pr.append(sA)
            if sB > 0.0:
                cols.append(7); pr.append(sB)
            D_u = D8[cols]
            pr_u = np.array(pr, dtype=float)
            cmap = {}
            for ck, _, idx in cuts_meta:
                hf = (n_cov - 1.0) / (n_cov - len(idx) - 2.0)
                st, bt = eval_fisher(D_u, C_emp * hf, pr_u, idx, dm_use)
                cmap[ck] = (float(st), float(bt[0] / st))
            sel = select_cuts(cmap, kP_grid, kB_grid, 0.25)
            sel["k018_sig"] = cmap["0.18_0.18"][0]
            sel["k018_bs"] = cmap["0.18_0.18"][1]
            mrows[f"A={lA}_B={lB}"] = sel
        out["bstoch_2d_grid"][mode] = mrows

    return out


def analyze_shape(shape, in_dir="."):
    res = json.load(open(os.path.join(in_dir, f"pb_results_{shape}.json")))
    arr = np.load(os.path.join(in_dir, f"pb_arrays_{shape}.npz"))
    derivs6 = arr["derivs"]
    C_emp = arr["C_emp"]
    C_gauss = arr["C_gauss"]
    mu_model = arr["mu_model"]
    k_P_c = arr["k_P_c"]
    k_B_c = arr["k_B_c"]
    k_OC_c = arr["k_OC_c"]
    tris = arr["tris"]
    nP = len(k_P_c); nB = len(tris); n_tot = derivs6.shape[1]
    n_cov = res["n_cov"]; nbar = res["nbar"]
    n_mock = arr["diff_gb3_poiss"].shape[0]

    t_A0, t_B1 = build_bstoch_templates(mu_model, nbar, k_P_c, k_B_c, tris, n_tot, mode="P_det")
    derivs8 = np.vstack([derivs6, t_A0[None, :], t_B1[None, :]])

    sp_gauss = 100.0 if shape == "local" else 1000.0
    prior_flat8 = np.array([1e12, 1e12, 3.0, 3.0, 5.0, 1e12, 1e12, 1e12], dtype=float)
    prior_gauss8 = np.array([sp_gauss, 1e12, 3.0, 3.0, 5.0, 1e12, 1e12, 1e12], dtype=float)
    prior_flat6 = prior_flat8[:6].copy()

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

    # 1. Exact linear-recovery sanity check (8-param flat = 100%, Gauss = R_rec)
    inj = 50.0 if shape == "local" else 500.0
    idx_chk = get_idx(0.14, 0.14)
    hf_chk = (n_cov - 1.0) / (n_cov - len(idx_chk) - 2.0)
    _, b_rec_flat = eval_fisher(derivs8, C_emp * hf_chk, prior_flat8, idx_chk, dm=inj * derivs8[0])
    inj_err_flat = abs(b_rec_flat[0] - inj) / inj
    sg_chk, b_rec_gauss = eval_fisher(derivs8, C_emp * hf_chk, prior_gauss8, idx_chk, dm=inj * derivs8[0])
    R_chk = 1.0 - (sg_chk / sp_gauss)**2
    inj_gauss_rec_frac = float(b_rec_gauss[0] / inj)
    # Also verify exact invariance of flat-prior f_NL to shifting data by exact Poisson B_shot = t_A0 + t_B1
    _, b_shift_chk = eval_fisher(derivs8, C_emp * hf_chk, prior_flat8, idx_chk, dm=t_A0 + t_B1)
    poiss_invariance_err = float(abs(b_shift_chk[0]))

    # 2. Covariance, OC, no-B_stoch, and prior/marginalization ablations (PRIMARY = 8-param flat)
    C_nc = C_emp.copy()
    C_nc[:nP, nP:nP+nB] = 0.0
    C_nc[nP:nP+nB, :nP] = 0.0
    cov_ablation = {}
    dm_gb3 = np.mean(arr["diff_gb3"], axis=0)
    dm_poiss = np.mean(arr["diff_gb3_poiss"], axis=0)
    for (kP, kB) in [(0.08, 0.08), (0.10, 0.10), (0.14, 0.14), (0.18, 0.18), (0.20, 0.10), (0.20, 0.12), (0.20, 0.18)]:
        idx = get_idx(kP, kB)
        hf = (n_cov - 1.0) / (n_cov - len(idx) - 2.0)
        sf, bf = eval_fisher(derivs8, C_emp * hf, prior_flat8, idx, dm_gb3)
        _, bfp = eval_fisher(derivs8, C_emp * hf, prior_flat8, idx, dm_poiss)
        s6, b6 = eval_fisher(derivs6, C_emp * hf, prior_flat6, idx, dm_gb3)
        _, b6p = eval_fisher(derivs6, C_emp * hf, prior_flat6, idx, dm_poiss)
        sn, bn = eval_fisher(derivs8, C_nc * hf, prior_flat8, idx, dm_gb3)
        sg, bg = eval_fisher(derivs8, C_gauss, prior_flat8, idx, dm_gb3)

        idx_oc = get_idx(kP, kB, min(kB, 0.14))
        hf_oc = (n_cov - 1.0) / (n_cov - len(idx_oc) - 2.0)
        so, bo = eval_fisher(derivs8, C_emp * hf_oc, prior_flat8, idx_oc, dm_gb3, use_pinv=True)

        idx_oc2 = get_idx(kP, kB, min(kB, 0.14), oc2_only=True)
        hf_oc2 = (n_cov - 1.0) / (n_cov - len(idx_oc2) - 2.0)
        so2, bo2 = eval_fisher(derivs8, C_emp * hf_oc2, prior_flat8, idx_oc2, dm_gb3)

        s_gprior, b_gprior = eval_fisher(derivs8, C_emp * hf, prior_gauss8, idx, dm_gb3)
        R_gprior = 1.0 - (s_gprior / sp_gauss)**2

        p_fix_pe = prior_flat8.copy(); p_fix_pe[5] = 1e-6
        s_fpe, _ = eval_fisher(derivs8, C_emp * hf, p_fix_pe, idx)
        p_fix_b2 = prior_flat8.copy(); p_fix_b2[2] = 1e-6; p_fix_b2[3] = 1e-6
        s_fb2, _ = eval_fisher(derivs8, C_emp * hf, p_fix_b2, idx)
        p_unm = np.array([1e12, 1e-6, 1e-6, 1e-6, 1e-6, 1e-6, 1e-6, 1e-6])
        s_unm, _ = eval_fisher(derivs8, C_emp * hf, p_unm, idx)

        idx_p = get_idx(kP)
        hf_p = (n_cov - 1.0) / (n_cov - len(idx_p) - 2.0)
        s_p, b_p = eval_fisher(derivs6, C_emp * hf_p, prior_flat6, idx_p, dm_gb3)

        cov_ablation[f"{kP:.2f}_{kB:.2f}"] = {
            "P_only_sig": s_p, "P_only_gb3_bs": float(b_p[0] / s_p),
            "PB_8p_sig": sf, "PB_8p_gb3_bs": float(bf[0] / sf), "PB_8p_poiss_bs": float(bfp[0] / sf),
            "PB_6p_nobstoch_sig": s6, "PB_6p_nobstoch_gb3_bs": float(b6[0] / s6), "PB_6p_nobstoch_poiss_bs": float(b6p[0] / s6),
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

    # 3. Covariance sample-size convergence (8-param flat)
    ncov_conv = {}
    V_cov = arr["V_cov"]
    for k_pair in [(0.10, 0.10), (0.14, 0.14), (0.18, 0.18), (0.20, 0.18)]:
        idx = get_idx(*k_pair)
        row = {}
        for nc in [240, 360, 480, 640, 800, 1000]:
            if nc <= V_cov.shape[0] and nc > len(idx) + 5:
                Cn = np.cov(V_cov[:nc], rowvar=False)
                hfn = (nc - 1.0) / (nc - len(idx) - 2.0)
                sn, _ = eval_fisher(derivs8, Cn * hfn, prior_flat8, idx)
                sr, _ = eval_fisher(derivs8, Cn, prior_flat8, idx)
                row[str(nc)] = {"sig_hartlap": sn, "sig_raw": sr}
        ncov_conv[f"{k_pair[0]:.2f}_{k_pair[1]:.2f}"] = row

    # 4. Control-variate variance-reduction factor (8-param flat at 0.14_0.14)
    idx_14 = get_idx(0.14, 0.14)
    hf_14 = (n_cov - 1.0) / (n_cov - len(idx_14) - 2.0)
    Cs14 = (C_emp * hf_14)[np.ix_(idx_14, idx_14)]
    sd14 = np.sqrt(np.maximum(np.diag(Cs14), 1e-300))
    Ri14 = np.linalg.inv(Cs14 / np.outer(sd14, sd14))
    Dw14 = derivs8[:, idx_14] / sd14[None, :]
    Pinv8 = np.diag([0.0, 0.0, 1/9.0, 1/9.0, 1/25.0, 0.0, 0.0, 0.0])
    Hi14 = np.linalg.inv(Dw14 @ Ri14 @ Dw14.T + Pinv8)
    b_null = (Hi14 @ (Dw14 @ (Ri14 @ (arr["diff_null"][:, idx_14] / sd14).T)))[0]
    b_grav = (Hi14 @ (Dw14 @ (Ri14 @ (arr["diff_grav"][:, idx_14] / sd14).T)))[0]
    cv_gain = float(np.var(b_null, ddof=1) / np.var(b_grav, ddof=1))

    # 5. Fine threshold sweep & mock sample-size convergence (8-param flat vs 6-param)
    kP_grid = res["kP_grid"]; kB_grid = res["kB_grid"]
    cuts_meta = []
    for kP in kP_grid:
        for kB in kB_grid:
            if kB <= kP + 1e-6:
                idx = get_idx(kP, kB)
                if n_cov > len(idx) + 5:
                    cuts_meta.append((f"{kP:.2f}_{kB:.2f}", abs(kP - kB) < 1e-9, idx))
    cut_keys = [m[0] for m in cuts_meta]
    is_eq = np.array([m[1] for m in cuts_meta])

    def precompute_cut_arrays(D_u, C_mat, nc_eff, prior_std, diff_mat):
        pinv = np.diag([0.0 if (not np.isfinite(s) or s > 1e11) else 1.0 / (s**2) for s in prior_std])
        sigs = np.empty(len(cuts_meta))
        B_mat = np.empty((len(cuts_meta), diff_mat.shape[0]))
        for ci, (_, _, idx) in enumerate(cuts_meta):
            hf = (nc_eff - 1.0) / (nc_eff - len(idx) - 2.0)
            Cs = (C_mat * hf)[np.ix_(idx, idx)]
            sd = np.sqrt(np.maximum(np.diag(Cs), 1e-300))
            Ri = np.linalg.inv(Cs / np.outer(sd, sd))
            Dw = D_u[:, idx] / sd[None, :]
            Hi = np.linalg.inv(Dw @ Ri @ Dw.T + pinv)
            sigs[ci] = math.sqrt(max(Hi[0, 0], 0.0))
            B_mat[ci] = (Hi @ (Dw @ (Ri @ (diff_mat[:, idx] / sd).T)))[0]
        return sigs, B_mat

    fine_thresholds = [round(0.15 + 0.01 * i, 2) for i in range(36)]
    fine_sweep = {}
    for pname, D_u, pr_u in [("flat_8p", derivs8, prior_flat8), ("flat_6p_nobstoch", derivs6, prior_flat6)]:
        fine_sweep[pname] = {}
        for mt in ["gb3_poiss", "gb3"]:
            sigs, B_mat = precompute_cut_arrays(D_u, C_emp, n_cov, pr_u, arr[f"diff_{mt}"])
            bs_m = np.mean(B_mat, axis=1) / sigs
            cmap = {k: (float(sigs[i]), float(bs_m[i])) for i, k in enumerate(cut_keys)}
            rows = []
            for thr in fine_thresholds:
                s = select_cuts(cmap, kP_grid, kB_grid, thr)
                s["thr"] = thr
                rows.append(s)
            fine_sweep[pname][mt] = rows

    sigs_f, B_poiss_f = precompute_cut_arrays(derivs8, C_emp, n_cov, prior_flat8, arr["diff_gb3_poiss"])
    nmock_conv = {}
    rng_nm = np.random.default_rng(77700 + (0 if shape == "local" else 1))
    for nm in [32, 64, 96, 128]:
        if nm <= n_mock:
            B_sub = B_poiss_f[:, :nm]
            bs_m = np.mean(B_sub, axis=1) / sigs_f
            cmap = {k: (float(sigs_f[i]), float(bs_m[i])) for i, k in enumerate(cut_keys)}
            sel = select_cuts(cmap, kP_grid, kB_grid, 0.25)
            ii = rng_nm.integers(0, nm, size=(2000, nm))
            bs_b = (B_sub[:, ii].mean(axis=2).T) / sigs_f[None, :]
            va = np.abs(bs_b) <= 0.25; ve = va & is_eq[None, :]
            sa = np.where(va, sigs_f[None, :], np.inf); se = np.where(ve, sigs_f[None, :], np.inf)
            ia = np.argmin(sa, axis=1); ie = np.argmin(se, axis=1)
            ok = np.isfinite(sa[np.arange(2000), ia]) & np.isfinite(se[np.arange(2000), ie])
            rats = se[ok, ie[ok]] / sa[ok, ia[ok]]
            q = np.percentile(rats, [5, 16, 50, 84, 95])
            sel.update({"boot_q05": float(q[0]), "boot_q16": float(q[1]), "boot_med": float(q[2]),
                        "boot_q84": float(q[3]), "boot_q95": float(q[4])})
            nmock_conv[str(nm)] = sel

    # 6. Joint (mock + covariance) bootstrap on gb3_poiss (8-param flat, 400 draws)
    n_jboot = 400
    rng_jb = np.random.default_rng(88800 + (0 if shape == "local" else 1))
    jb_rats = []
    jb_pairs = {}
    diff_poiss = arr["diff_gb3_poiss"]
    active_meta = [m for m in cuts_meta if float(m[0].split("_")[1]) >= 0.12 or m[1]]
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
            sig_c, bv_c = eval_fisher(derivs8, C_b * hf, prior_flat8, idx, dm_b)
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

    # 7. Stochastic bispectrum prior sweep across f_NL=0, nonzero(+), and nonzero(-) suites!
    bstoch_prior_sweep = {
        "fnl_zero": run_bstoch_prior_sweep_for_suite(
            os.path.join(in_dir, f"pb_arrays_{shape}.npz"),
            os.path.join(in_dir, f"pb_results_{shape}.json"),
            n_boot=2000, seed_off=(0 if shape == "local" else 10),
        )
    }
    nz_npz = os.path.join(in_dir, f"pb_nonzero_arrays_{shape}.npz")
    nz_js = os.path.join(in_dir, f"pb_nonzero_results_{shape}.json")
    if os.path.exists(nz_npz) and os.path.exists(nz_js):
        bstoch_prior_sweep["fnl_nonzero_pos"] = run_bstoch_prior_sweep_for_suite(
            nz_npz, nz_js, n_boot=2000, seed_off=(20 if shape == "local" else 30),
        )
    nzn_npz = os.path.join(in_dir, f"pb_nonzero_neg_arrays_{shape}.npz")
    nzn_js = os.path.join(in_dir, f"pb_nonzero_neg_results_{shape}.json")
    if os.path.exists(nzn_npz) and os.path.exists(nzn_js):
        bstoch_prior_sweep["fnl_nonzero_neg"] = run_bstoch_prior_sweep_for_suite(
            nzn_npz, nzn_js, n_boot=2000, seed_off=(40 if shape == "local" else 50),
        )

    # 8. Template robustness check (P_det vs P_tot vs b1E^2 P_lin vs +dP_det/dtheta/nbar)
    cosmo = Cosmology()
    P_B_lin = cosmo.P_lin(k_B_c, res["z"]) * 4.0
    t_A0_tot, t_B1_tot = build_bstoch_templates(mu_model, nbar, k_P_c, k_B_c, tris, n_tot, mode="P_tot")
    t_A0_lin, t_B1_lin = build_bstoch_templates(mu_model, nbar, k_P_c, k_B_c, tris, n_tot, P_B_override=P_B_lin)
    D_shot_resp = np.zeros_like(derivs6)
    Peps = 1.0 / nbar
    for ip in range(5):
        dP_B = np.interp(k_B_c, k_P_c, derivs6[ip, :nP])
        for ti, (i, j, l) in enumerate(tris):
            D_shot_resp[ip, nP + ti] = Peps * (dP_B[i] + dP_B[j] + dP_B[l])

    template_check = {}
    for tname, D_t in [
        ("P_det", derivs8),
        ("P_tot", np.vstack([derivs6, t_A0_tot[None, :], t_B1_tot[None, :]])),
        ("P_lin", np.vstack([derivs6, t_A0_lin[None, :], t_B1_lin[None, :]])),
        ("P_det_plus_dPresp", np.vstack([derivs6 + D_shot_resp, t_A0[None, :], t_B1[None, :]])),
    ]:
        cmap_t = {}
        for kP in kP_grid:
            for kB in kB_grid:
                if kB > kP + 1e-6:
                    continue
                idx = get_idx(kP, kB)
                hf = (n_cov - 1.0) / (n_cov - len(idx) - 2.0)
                st, bt = eval_fisher(D_t, C_emp * hf, prior_flat8, idx, dm_poiss)
                cmap_t[f"{kP:.2f}_{kB:.2f}"] = (st, float(bt[0] / st))
        sel_t = select_cuts(cmap_t, kP_grid, kB_grid, 0.25)
        sel_t["k018_sig"] = cmap_t["0.18_0.18"][0]
        sel_t["k018_bs"] = cmap_t["0.18_0.18"][1]
        template_check[tname] = sel_t

    out = {
        "shape": shape,
        "primary_model": "8-param P+B (flat f_NL, A_shot0, B_shot)",
        "inj_check_rel_err_flat": float(inj_err_flat),
        "inj_check_gauss_rec_frac": inj_gauss_rec_frac,
        "inj_check_gauss_analytic_R": float(R_chk),
        "exact_poisson_shift_invariance_err": poiss_invariance_err,
        "control_variate_var_reduction_k014": cv_gain,
        "cov_and_prior_ablation": cov_ablation,
        "ncov_convergence": ncov_conv,
        "nmock_convergence_gb3_poiss": nmock_conv,
        "joint_mock_cov_bootstrap_gb3_poiss_025": joint_boot,
        "fine_threshold_sweep": fine_sweep,
        "bstoch_prior_sweep": bstoch_prior_sweep,
        "bstoch_template_robustness": template_check,
    }
    out_path = os.path.join(in_dir, f"ablations_{shape}.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)

    print(f"=== ABLATIONS [{shape.upper()}] (8p flat inj_err={inj_err_flat:.2e}, poiss_inv={poiss_invariance_err:.2e}, CV={cv_gain:.1f}x) ===")
    for k, v in cov_ablation.items():
        print(f"  ({k}): P={v['P_only_sig']:.1f} | PB8={v['PB_8p_sig']:.1f}(gb3={v['PB_8p_gb3_bs']:+.2f},poiss={v['PB_8p_poiss_bs']:+.2f}) "
              f"| PB6={v['PB_6p_nobstoch_sig']:.1f}(poiss={v['PB_6p_nobstoch_poiss_bs']:+.2f}) | OC2={v['PBOC2_sig']:.1f}({v['PBOC2_gb3_bs']:+.2f})")
    print(f"  Joint (mock+cov) boot 8p gb3_poiss @ 0.25: med={joint_boot['median']:.3f}, 68%=[{joint_boot['q16']:.3f},{joint_boot['q84']:.3f}], 90%=[{joint_boot['q05']:.3f},{joint_boot['q95']:.3f}]")
    print("  Poisson-centered EFT prior sweep N(1, sig_c^2) [fnl_zero]:")
    for lbl, r in bstoch_prior_sweep["fnl_zero"]["poisson_centered_1_1"].items():
        print(f"    sig_c={lbl:>5s}: UNCON {r['ratio']:.3f} ({r['matched']}/{r['asym']}, boot68=[{r['boot_q16']:.3f},{r['boot_q84']:.3f}]) | "
              f"MONO {r['mono_ratio']:.3f} ({r['mono_matched']}/{r['mono_asym']})")
    return out


if __name__ == "__main__":
    for sh in ["local", "equilateral"]:
        if os.path.exists(f"pb_arrays_{sh}.npz"):
            analyze_shape(sh)
