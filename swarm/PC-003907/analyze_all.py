#!/usr/bin/env python3
"""Comprehensive statistical analysis, bootstrap power-law fits, ensemble radial profiles,
and convergence tables for PC-003907."""
import csv, glob, json, os, sys
import numpy as np

WORKDIR = os.path.dirname(os.path.abspath(__file__))

def read_csv(path):
    if not os.path.exists(path):
        return []
    with open(path) as f:
        return list(csv.DictReader(f))

def col(rows, k, default=np.nan):
    out = np.empty(len(rows), dtype=np.float64)
    for i, r in enumerate(rows):
        v = r.get(k, "")
        try:
            out[i] = float(v) if v not in ("", "None", "nan") else default
        except Exception:
            out[i] = default
    return out

def boot_fit(x, y, n_boot=2000, seed=0):
    m = np.isfinite(x) & np.isfinite(y) & (x > 0) & (y > 0)
    lx, ly = np.log(x[m]), np.log(y[m])
    n = len(lx)
    if n < 3:
        return dict(n=n, slope=np.nan, se=np.nan, ci95=[np.nan, np.nan], intercept=np.nan, r2=np.nan)
    A = np.vstack([lx, np.ones(n)]).T
    slope, intercept = np.linalg.lstsq(A, ly, rcond=None)[0]
    yhat = slope * lx + intercept
    ss_res = float(np.sum((ly - yhat) ** 2))
    ss_tot = float(np.sum((ly - np.mean(ly)) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else np.nan
    rng = np.random.default_rng(seed)
    bs = np.empty(n_boot)
    for b in range(n_boot):
        idx = rng.integers(0, n, size=n)
        Ab = A[idx]
        bs[b] = np.linalg.lstsq(Ab, ly[idx], rcond=None)[0][0]
    lo, hi = np.percentile(bs, [2.5, 97.5])
    return dict(n=int(n), slope=float(slope), se=float(np.std(bs, ddof=1)),
                ci95=[float(lo), float(hi)], intercept=float(intercept), r2=float(r2))

def boot_med_ci(arr, n_boot=1000, seed=0):
    a = arr[np.isfinite(arr)]
    if len(a) == 0:
        return np.nan, np.nan, np.nan
    med = float(np.median(a))
    if len(a) == 1:
        return med, med, med
    rng = np.random.default_rng(seed)
    bm = [float(np.median(a[rng.integers(0, len(a), len(a))])) for _ in range(n_boot)]
    lo, hi = np.percentile(bm, [15.865, 84.135])
    return med, float(lo), float(hi)

def extract_ens_lengths(npz_path, N_val, p_str, kind, dim, L_approx):
    """Extract ensemble-averaged Shimada (xi1, xi2, xi3) and Richard (xi_pi) from saved profiles."""
    if not os.path.exists(npz_path):
        return {}
    d = np.load(npz_path)
    key = f"N{N_val}_{p_str}_{kind}".replace("-", "m").replace("+", "p").replace(".", "d")
    if f"{key}__n" not in d:
        return {}
    n_modes = int(d[f"{key}__n"][0])
    if n_modes == 0:
        return {}
    cnt_v = d[f"{key}__sum_cnt_valid"]
    sE = d[f"{key}__sum_sE"]
    sEn = d[f"{key}__sum_avgEn"]
    sN2 = d[f"{key}__sum_avgN2"]
    rbins = np.arange(0.0, 60.5, 0.5)
    rmid = 0.5 * (rbins[:-1] + rbins[1:])
    rmax = 0.45 * L_approx
    valid = (cnt_v > 0) & (rmid <= rmax)
    if not np.any(valid):
        return {}
    avgEn = np.zeros_like(rmid)
    avgEn[valid] = sEn[valid] / cnt_v[valid]
    avgN2 = np.zeros_like(rmid)
    avgN2[valid] = sN2[valid] / cnt_v[valid]
    # xi1: first r where avgEn turns positive after being negative
    xi1 = np.nan
    saw_neg = False
    for i in np.where(valid)[0]:
        if avgEn[i] < 0:
            saw_neg = True
        elif saw_neg:
            # Linear interpolation
            if i > 0 and avgEn[i - 1] < 0:
                t = -avgEn[i - 1] / (avgEn[i] - avgEn[i - 1])
                xi1 = float(rmid[i - 1] + t * (rmid[i] - rmid[i - 1]))
            else:
                xi1 = float(rmid[i])
            break
    # Lambda(r) = cumsum(sum_sE) / n_modes
    lam = np.cumsum(sE) / n_modes
    rm_idx = np.where(rmid <= rmax)[0]
    lam_sub = lam[rm_idx]
    rm_sub = rmid[rm_idx]
    xi2, xi3 = np.nan, np.nan
    if np.any(lam_sub < 0):
        imin = int(np.argmin(lam_sub))
        xi2 = float(rm_sub[imin])
        after = np.where((np.arange(len(lam_sub)) > imin) & (lam_sub >= 0))[0]
        if len(after) > 0:
            ia = after[0]
            if ia > 0 and lam_sub[ia - 1] < 0:
                t = -lam_sub[ia - 1] / (lam_sub[ia] - lam_sub[ia - 1])
                xi3 = float(rm_sub[ia - 1] + t * (rm_sub[ia] - rm_sub[ia - 1]))
            else:
                xi3 = float(rm_sub[ia])
    # xi_pi: peak of r^{2(d-1)} * avgN2 (exclude r > 0.38*L to avoid PBC boundary bump)
    mask_pi = valid & (rmid <= 0.38 * L_approx)
    xi_pi = np.nan
    if np.any(mask_pi):
        ip = np.where(mask_pi)[0]
        rpow = avgN2[ip] * (rmid[ip] ** (2.0 * (dim - 1)))
        xi_pi = float(rmid[ip[int(np.argmax(rpow))]])
    return dict(n_modes=n_modes, xi1_ens=xi1, xi2_ens=xi2, xi3_ens=xi3, xi_pi_ens=xi_pi)

def analyze_suite(data_dir, suite_names, label):
    pack, modes, dips = [], [], []
    prof_files = []
    for sn in suite_names:
        pack.extend(read_csv(os.path.join(data_dir, f"{sn}_pack.csv")))
        modes.extend(read_csv(os.path.join(data_dir, f"{sn}_modes.csv")))
        dips.extend(read_csv(os.path.join(data_dir, f"{sn}_dipoles.csv")))
        pf = os.path.join(data_dir, f"{sn}_profiles.npz")
        if os.path.exists(pf):
            prof_files.append(pf)
    if not pack:
        return None
    dim = int(pack[0]["dim"])
    alpha = float(pack[0]["alpha"])
    Ns = sorted({int(r["N"]) for r in pack})
    ps = sorted({float(r["p_target"]) for r in pack}, reverse=True)

    summary = dict(label=label, dim=dim, alpha=alpha, Ns=Ns, pressures=ps, tables={}, fits={}, hyb_bins={})

    for N in Ns:
        rows_N = []
        for pt in ps:
            pbuf = f"{pt:.0e}"
            pk_sub = [r for r in pack if int(r["N"]) == N and float(r["p_target"]) == pt]
            if not pk_sub:
                continue
            pk_pd = [r for r in pk_sub if int(r["is_pd"]) == 1]
            L_med = float(np.median(col(pk_pd if pk_pd else pk_sub, "L")))
            dz_med = float(np.median(col(pk_pd, "dz_iso"))) if pk_pd else np.nan
            p_med = float(np.median(col(pk_pd, "p"))) if pk_pd else np.nan
            mu_med = float(np.median(col(pk_pd, "mu"))) if pk_pd else np.nan
            k_eff = float(np.median(col(pk_pd, "mean_k_eff"))) if pk_pd else np.nan
            w_scale = np.sqrt(k_eff) if k_eff > 0 else 1.0
            w_ph1_med = float(np.median(col(pk_pd, "w_ph1"))) if pk_pd else np.nan
            w_min_med = float(np.median(col(pk_pd, "w_min"))) if pk_pd else np.nan
            rec = dict(
                N=N, p_target=pt, p=p_med, dz_iso=dz_med, L=L_med,
                n_pack=len(pk_sub), n_pd=len(pk_pd),
                frac_conv=float(np.mean(col(pk_sub, "conv"))),
                mu=mu_med, mean_k_eff=k_eff, w_ph1=w_ph1_med, w_min=w_min_med,
                w_min_norm=w_min_med / w_scale,
                eig_res0_med=float(np.median(col(pk_pd, "eig_res0"))) if pk_pd else np.nan,
            )
            # Mode 0 stats
            for kind in ("harm", "quartic", "cubic", "phm"):
                ms_all = [r for r in modes if int(r["N"]) == N and float(r["p_target"]) == pt and int(r["mode_idx"]) == 0 and r["kind"] == kind]
                ms = [r for r in ms_all if int(r["ok"]) == 1]
                rec[f"ok_{kind}0"] = len(ms) / len(ms_all) if ms_all else np.nan
                if ms:
                    rec[f"w_{kind}0"] = float(np.median(col(ms, "omega")))
                    rec[f"w_{kind}0_norm"] = rec[f"w_{kind}0"] / w_scale
                    rec[f"Ne_{kind}0"] = float(np.median(col(ms, "Ne")))
                    rec[f"Ne_{kind}0_mean"] = float(np.mean(col(ms, "Ne")))
                    rec[f"ovh_{kind}0"] = float(np.median(col(ms, "ov_h")))
                    rec[f"sub_{kind}0"] = float(np.median(col(ms, "sub_proj")))
                    rec[f"dw2_{kind}0"] = float(np.median(col(ms, "dw2_rel")))
                    rec[f"xi1_{kind}0"] = float(np.median(col(ms, "xi1")))
                    rec[f"xi2_{kind}0"] = float(np.median(col(ms, "xi2")))
                    rec[f"xi3_{kind}0"] = float(np.median(col(ms, "xi3")))
                    rec[f"xi_pi_{kind}0"] = float(np.median(col(ms, "xi_pi")))
                    rec[f"chiNe_{kind}0"] = float(np.median(col(ms, "chi_Ne"))) / k_eff
                    rec[f"fperp2_{kind}0"] = float(np.median(col(ms, "f_perp2")))
                    rec[f"fnegE_{kind}0"] = float(np.median(col(ms, "f_neg_E")))
                    rec[f"eqres_{kind}0"] = float(np.median(col(ms, "eq_res")))
                    spm = col(ms, "spm_ratio")
                    rec[f"spm_{kind}0"] = float(np.nanmedian(spm))
                    rec[f"frac_spm_gt3_{kind}0"] = float(np.nanmean(spm > 3.0))
                    if kind in ("cubic", "phm"):
                        rec[f"ovq_{kind}0"] = float(np.nanmedian(col(ms, "ov_q")))
                    if kind == "cubic":
                        sc = col(ms, "s_c")
                        sbp = col(ms, "s_break_pos")
                        rec["s_c0"] = float(np.nanmedian(sc))
                        rec["s_bp0"] = float(np.nanmedian(sbp))
                        rec["sc_over_sbp0"] = float(np.nanmedian(sc / sbp))
                        rec["sval_over_sc0"] = float(np.nanmedian(col(ms, "s_valid_over_sc")))
                        rec["sval_over_sbp0"] = float(np.nanmedian(col(ms, "s_valid_over_sbp")))
                        rec["n_open_sc0"] = float(np.nanmedian(col(ms, "n_open_at_sc")))
                        rec["n_new_sc0"] = float(np.nanmedian(col(ms, "n_new_at_sc")))
                        rec["dU_err_sc0"] = float(np.nanmedian(col(ms, "dU_rel_err_at_sc")))
                        rec["dU_err_hsc0"] = float(np.nanmedian(col(ms, "dU_rel_err_at_half_sc")))
                        rec["dU_sbp_V3_0"] = float(np.nanmedian(col(ms, "dU_at_sbp_over_V3")))
            # Ratio w3/w4 matched on same sample
            q_map = {(int(r["seed"]), int(r["mode_idx"])): r for r in modes if int(r["N"])==N and float(r["p_target"])==pt and r["kind"]=="quartic" and int(r["ok"])==1}
            c_map = {(int(r["seed"]), int(r["mode_idx"])): r for r in modes if int(r["N"])==N and float(r["p_target"])==pt and r["kind"]=="cubic" and int(r["ok"])==1}
            ratios34 = []
            for key_sm, rq in q_map.items():
                if key_sm in c_map and float(c_map[key_sm]["ov_q"]) > 0.9:
                    ratios34.append(float(c_map[key_sm]["omega"]) / float(rq["omega"]))
            rec["w3_over_w4"] = float(np.median(ratios34)) if ratios34 else np.nan

            # Ensemble radial profile lengths (preferring matching suite file)
            for pf in prof_files:
                for pkind in ("harm0", "quar0", "cubi0", "phm0", "dip"):
                    el = extract_ens_lengths(pf, N, pbuf, pkind, dim, L_med)
                    if el:
                        for ek, ev in el.items():
                            rec[f"{ek}_{pkind}"] = ev

            # Protocol B: dipole responses & dipole-seeded NQEs
            ds = [r for r in dips if int(r["N"]) == N and float(r["p_target"]) == pt]
            if ds:
                rec["n_dip"] = len(ds)
                rec["w_dip_med"] = float(np.nanmedian(col(ds, "w_dip")))
                rec["w_dip_mean"] = float(np.nanmean(col(ds, "w_dip")))
                rec["w_dip_norm"] = rec["w_dip_med"] / w_scale
                rec["Ne_dip"] = float(np.nanmedian(col(ds, "Ne_dip")))
                rec["xi1_dip"] = float(np.nanmedian(col(ds, "xi1_dip")))
                for dk in ("q", "c", "p"):
                    okm = col(ds, f"ok_{dk}") == 1
                    rec[f"dip_ok_{dk}"] = float(np.mean(okm))
                    if np.any(okm):
                        sub = [r for r, ok in zip(ds, okm) if ok]
                        rec[f"w_dip_{dk}"] = float(np.nanmedian(col(sub, f"w_{dk}")))
                        rec[f"w_dip_{dk}_norm"] = rec[f"w_dip_{dk}"] / w_scale
                        rec[f"Ne_dip_{dk}"] = float(np.nanmedian(col(sub, f"Ne_{dk}")))
                        rec[f"xi1_dip_{dk}"] = float(np.nanmedian(col(sub, f"xi1_{dk}")))
                        if dk == "q":
                            new_sub = [r for r in sub if int(r["is_new_q"]) == 1]
                            noh_sub = [r for r in sub if (r["ov_q_q0"] != "" and float(r["ov_q_q0"]) < 0.9)]
                            rec["frac_new_q"] = len(new_sub) / len(sub)
                            rec["frac_halo_q0"] = 1.0 - (len(noh_sub) / len(sub)) if sub else np.nan
                            rec["w_dip_q_new_norm"] = float(np.nanmedian(col(new_sub, "w_q"))) / w_scale if new_sub else np.nan
                            rec["w_dip_q_nohalo_norm"] = float(np.nanmedian(col(noh_sub, "w_q"))) / w_scale if noh_sub else np.nan
                            rec["chiNe_dip_q"] = float(np.nanmedian(col(sub, "chiNe_q"))) / k_eff
                            rec["ov_qc_dip"] = float(np.nanmedian(col(sub, "ov_qc")))
                            rec["ov_qp_dip"] = float(np.nanmedian(col(sub, "ov_qp")))
                            rec["ov_qu_dip"] = float(np.nanmedian(col(sub, "ov_qu")))
                        if dk == "c":
                            new_c = [r for r in sub if int(r["is_new_c"]) == 1]
                            rec["w_dip_c_new_norm"] = float(np.nanmedian(col(new_c, "w_c"))) / w_scale if new_c else np.nan
                            rec["spm_dip_c"] = float(np.nanmedian(col(sub, "spm_c")))
                            sc_d = col(sub, "s_c_c"); sbp_d = col(sub, "s_bp_c")
                            rec["sc_over_sbp_dip_c"] = float(np.nanmedian(sc_d / sbp_d))
            rows_N.append(rec)

        summary["tables"][str(N)] = rows_N
        # Fits over unjamming regime dz_iso <= 0.35 (2D) or <= 0.8 (3D)
        dz_arr = np.array([r["dz_iso"] for r in rows_N])
        p_arr = np.array([r["p"] for r in rows_N])
        dz_cut = 0.35 if dim == 2 else 0.80
        m_u = np.isfinite(dz_arr) & (dz_arr <= dz_cut) & (dz_arr > 0)
        fits_N = {}
        def try_fit(name, x, y, mask=m_u):
            if np.sum(mask) >= 3:
                fits_N[name] = boot_fit(x[mask], y[mask])
        try_fit("dz_vs_p", p_arr, dz_arr)
        try_fit("mu_vs_dz", dz_arr, np.array([r["mu"] for r in rows_N]))
        for fld in ["w_dip_norm", "w_dip_q_norm", "w_dip_q_new_norm", "w_dip_q_nohalo_norm",
                    "w_dip_c_norm", "w_dip_c_new_norm", "w_dip_p_norm",
                    "w_harm0_norm", "w_quartic0_norm", "w_cubic0_norm", "w_phm0_norm",
                    "Ne_harm0", "Ne_quartic0", "Ne_cubic0", "Ne_phm0",
                    "Ne_dip_q", "Ne_dip_c", "Ne_dip",
                    "xi1_ens_harm0", "xi1_ens_quar0", "xi1_ens_cubi0", "xi1_ens_phm0", "xi1_ens_dip",
                    "xi2_ens_harm0", "xi2_ens_quar0", "xi2_ens_cubi0",
                    "xi3_ens_harm0", "xi3_ens_quar0", "xi3_ens_cubi0",
                    "xi_pi_ens_quar0", "xi_pi_ens_cubi0",
                    "xi1_quartic0", "xi1_cubic0", "xi1_dip_q", "xi1_dip_c",
                    "s_c0", "s_bp0", "sc_over_sbp0", "chiNe_quartic0", "spm_cubic0"]:
            vals = np.array([r.get(fld, np.nan) for r in rows_N])
            try_fit(f"{fld}_vs_dz", dz_arr, vals)
            if "xi" in fld or "Ne" in fld:
                try_fit(f"{fld}_vs_p", p_arr, vals)
        summary["fits"][str(N)] = fits_N

    # Hybridization-binned analysis across all modes (m=0,1,2) in unjamming regime (p <= 1e-2)
    hyb_edges = [0.0, 0.5, 0.8, 1.0, 1.25, 1.6, 2.5, 100.0]
    for kind in ("quartic", "cubic", "phm"):
        bins = []
        sub = [r for r in modes if r["kind"] == kind and int(r["ok"]) == 1 and float(r["p_target"]) <= 1e-2]
        if not sub:
            continue
        wr = col(sub, "w_over_wph1")
        ovh = col(sub, "ov_h")
        subp = col(sub, "sub_proj")
        dw2 = col(sub, "dw2_rel")
        ner = col(sub, "Ne") / np.maximum(np.array([float(r.get("Ne", np.nan)) for r in sub]), 1.0)
        # Match harm Ne
        hmap = {(int(r["N"]), int(r["seed"]), float(r["p_target"]), int(r["mode_idx"])): float(r["Ne"])
                for r in modes if r["kind"] == "harm" and int(r["ok"]) == 1}
        ne_ratio = np.array([float(r["Ne"]) / hmap.get((int(r["N"]), int(r["seed"]), float(r["p_target"]), int(r["mode_idx"])), np.nan) for r in sub])
        for lo, hi in zip(hyb_edges[:-1], hyb_edges[1:]):
            bm = (wr >= lo) & (wr < hi)
            if np.sum(bm) < 5:
                continue
            bins.append(dict(
                w_ratio_lo=lo, w_ratio_hi=hi, n=int(np.sum(bm)),
                ov_h_med=float(np.median(ovh[bm])),
                ov_h_iqr=[float(np.percentile(ovh[bm], 25)), float(np.percentile(ovh[bm], 75))],
                sub_proj_med=float(np.median(subp[bm])),
                dw2_med=float(np.median(dw2[bm])),
                Ne_over_Ne2_med=float(np.nanmedian(ne_ratio[bm])),
            ))
        summary["hyb_bins"][kind] = bins

    return summary

def print_summary(s):
    if s is None:
        return
    print(f"\n==================== {s['label']} (d={s['dim']}, alpha={s['alpha']}) ====================")
    for N_s, rows in s["tables"].items():
        print(f"\n--- N={N_s} ---")
        hdr = "pt       dz_iso  n_pd  w_ph1    w_h0_n   w_q0_n   w_c0_n   w_dip_n  w_dq_n   w_dqnh   ovh_q0  ovh_c0  ovq_c0  ovq_p0  sub_q0  Ne_h0   Ne_q0   xi1e_h  xi1e_q  xi1e_c  xi3e_q  spm_c0  chiNe_q sc/sbp  dUerr_sc"
        print(hdr)
        for r in rows:
            def g(k, fmt="{:.3g}"):
                v = r.get(k, np.nan)
                return ("   -    " if not np.isfinite(v) else fmt.format(v)).ljust(8)
            print(f"{r['p_target']:<8.0e} {r['dz_iso']:<7.4f} {r['n_pd']:<5d} "
                  f"{g('w_ph1','{:.2e}')} {g('w_harm0_norm','{:.2e}')} {g('w_quartic0_norm','{:.2e}')} {g('w_cubic0_norm','{:.2e}')} "
                  f"{g('w_dip_norm','{:.2e}')} {g('w_dip_q_norm','{:.2e}')} {g('w_dip_q_nohalo_norm','{:.2e}')} "
                  f"{g('ovh_quartic0','{:.4f}')} {g('ovh_cubic0','{:.4f}')} {g('ovq_cubic0','{:.4f}')} {g('ovq_phm0','{:.4f}')} {g('sub_quartic0','{:.4f}')} "
                  f"{g('Ne_harm0','{:.1f}')} {g('Ne_quartic0','{:.1f}')} "
                  f"{g('xi1_ens_harm0','{:.2f}')} {g('xi1_ens_quar0','{:.2f}')} {g('xi1_ens_cubi0','{:.2f}')} {g('xi3_ens_quar0','{:.2f}')} "
                  f"{g('spm_cubic0','{:.3f}')} {g('chiNe_quartic0','{:.2f}')} {g('sc_over_sbp0','{:.1f}')} {g('dU_err_sc0','{:.2f}')}")
        print(f"Fits (N={N_s}, unjamming window):")
        for fk, fv in s["fits"][N_s].items():
            if fv["n"] >= 3 and np.isfinite(fv["slope"]):
                print(f"  {fk:<28s}: {fv['slope']:+.3f} ± {fv['se']:.3f}  95%CI=[{fv['ci95'][0]:+.3f},{fv['ci95'][1]:+.3f}]  R2={fv['r2']:.4f} (n={fv['n']})")
    for kind, bins in s["hyb_bins"].items():
        print(f"\nHybridization bins ({kind}, p<=1e-2):")
        for b in bins:
            print(f"  w2/wph1 in [{b['w_ratio_lo']:.2f},{b['w_ratio_hi']:.2f}): n={b['n']:<4d} ov_h={b['ov_h_med']:.4f} IQR={b['ov_h_iqr'][0]:.3f}..{b['ov_h_iqr'][1]:.3f} sub_proj={b['sub_proj_med']:.4f} Ne/Ne2={b['Ne_over_Ne2_med']:.3f}")

if __name__ == "__main__":
    data_dir = sys.argv[1] if len(sys.argv) > 1 else os.path.join(WORKDIR, "data")
    out_json = os.path.join(data_dir, "analysis_summary.json")
    all_s = {}
    for label, snames in [
        ("2D Harmonic", ["main2d", "big2d"]),
        ("3D Harmonic", ["main3d"]),
        ("2D Hertzian", ["hertz2d"]),
        ("Smoke", ["smoke"]),
    ]:
        s = analyze_suite(data_dir, snames, label)
        if s:
            all_s[label] = s
            print_summary(s)
    with open(out_json, "w") as f:
        json.dump(all_s, f, indent=2)
    print(f"\nSaved {out_json}")
