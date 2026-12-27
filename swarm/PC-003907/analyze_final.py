#!/usr/bin/env python3
"""Final merged statistical analyzer for PC-003907:
Merges main2d + saved2d4k (2D harmonic N=1024, 4096), saved3d + extra3d (3D harmonic N=1000, 4000),
hertz2d (2D Hertzian alpha=2.5 N=1024), and spring_bias_2d4k (halo-free Stage-2 catalog).
Computes bootstrap (2000 resamples) power-law fits with 95% CIs, ensemble-averaged radial profiles
(Shimada xi1,xi2,xi3 & Richard xi_pi), hybridization subspace projections, Kapteijns Eq.(15-16)
checks, anharmonicity universality, contact-breaking dU(s) breakdown, and convergence diagnostics."""
import csv, json, os, sys
import numpy as np

WORKDIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, WORKDIR)
import analyze_all as aa

def read_dedup(paths, key_fn):
    out = []
    seen = set()
    for p in paths:
        if not os.path.exists(p): continue
        for r in aa.read_csv(p):
            k = key_fn(r)
            if k in seen: continue
            seen.add(k)
            out.append(r)
    return out

def analyze_spring_bias(path):
    rows = aa.read_csv(path)
    if not rows: return None
    pts = sorted({float(r["pt"]) for r in rows}, reverse=True)
    tbl = []
    for pt in pts:
        sub_q = [r for r in rows if float(r["pt"]) == pt and r["kind"] == "quartic"]
        sub_c = [r for r in rows if float(r["pt"]) == pt and r["kind"] == "cubic"]
        if not sub_q and not sub_c: continue
        dz = float(np.median(aa.col(sub_q + sub_c, "dz_iso")))
        wmin = float(np.median(aa.col(sub_q + sub_c, "w_min")))
        rec = dict(pt=pt, dz_iso=dz, w_min=wmin,
                   n_q=len(sub_q), n_c=len(sub_c))
        for tag, sub in [("q", sub_q), ("c", sub_c)]:
            if sub:
                rec[f"n_seeds_{tag}"] = len({int(r["seed"]) for r in sub})
                rec[f"w_{tag}_raw"] = float(np.nanmedian(aa.col(sub, "w_raw")))
                rec[f"w_{tag}_mean"] = float(np.nanmean(aa.col(sub, "w_raw")))
                rec[f"w_{tag}_unb"] = float(np.nanmedian(aa.col(sub, "w_unb")))
                rec[f"Ne_{tag}_raw"] = float(np.nanmedian(aa.col(sub, "Ne_raw")))
                rec[f"xi1_{tag}_raw"] = float(np.nanmedian(aa.col(sub, "xi1_raw")))
                rec[f"ov_unb_{tag}"] = float(np.nanmedian(aa.col(sub, "ov_unb")))
                rec[f"n_spr_{tag}"] = float(np.nanmedian(aa.col(sub, "n_springs")))
                rec[f"ok_unb_{tag}"] = float(np.nanmean(aa.col(sub, "ok_unb")))
                rec[f"n_spr0_{tag}"] = int(np.sum(aa.col(sub, "n_springs") == 0))
                rec[f"n_ovunb99_{tag}"] = int(np.sum(aa.col(sub, "ov_unb") >= 0.99))
                ovh0 = aa.col(sub, "ov_h0")
                if np.any(np.isfinite(ovh0)):
                    rec[f"ov_h0_{tag}"] = float(np.nanmedian(ovh0))
        tbl.append(rec)
    # Fits in unjamming window dz_iso <= 0.35
    dz_a = np.array([r["dz_iso"] for r in tbl])
    m = dz_a <= 0.35
    fits = {}
    for fk in ["w_min", "w_q_raw", "w_q_mean", "w_q_unb", "w_c_raw", "w_c_mean", "w_c_unb", "Ne_q_raw", "Ne_c_raw", "xi1_q_raw", "xi1_c_raw"]:
        y = np.array([r.get(fk, np.nan) for r in tbl])
        if np.sum(m & np.isfinite(y) & (y > 0)) >= 3:
            fits[f"{fk}_vs_dz"] = aa.boot_fit(dz_a[m], y[m])
    # Also broader fit dz_iso <= 1.0
    m2 = dz_a <= 1.0
    for fk in ["w_q_raw", "w_q_unb", "w_c_raw", "w_c_unb", "w_min", "xi1_q_raw", "xi1_c_raw"]:
        y = np.array([r.get(fk, np.nan) for r in tbl])
        if np.sum(m2 & np.isfinite(y) & (y > 0)) >= 3:
            fits[f"{fk}_vs_dz_le1"] = aa.boot_fit(dz_a[m2], y[m2])
    return dict(table=tbl, fits=fits)

def run_merged(data_dir):
    out = {}
    specs = [
        ("2D_Harmonic", ["main2d", "saved2d4k"], 2, 2.0),
        ("3D_Harmonic", ["saved3d", "extra3d"], 3, 2.0),
        ("2D_Hertzian", ["hertz2d", "hertz2d_b"], 2, 2.5),
    ]
    for label, snames, dim, alpha in specs:
        pack = read_dedup([os.path.join(data_dir, f"{s}_pack.csv") for s in snames],
                          lambda r: (int(r["N"]), int(r["seed"]), float(r["p_target"])))
        modes = read_dedup([os.path.join(data_dir, f"{s}_modes.csv") for s in snames],
                           lambda r: (int(r["N"]), int(r["seed"]), float(r["p_target"]), int(r["mode_idx"]), r["kind"]))
        dips = read_dedup([os.path.join(data_dir, f"{s}_dipoles.csv") for s in snames],
                          lambda r: (int(r["N"]), int(r["seed"]), float(r["p_target"]), int(r["dip_idx"])))
        prof_files = [os.path.join(data_dir, f"{s}_profiles.npz") for s in snames if os.path.exists(os.path.join(data_dir, f"{s}_profiles.npz"))]
        if not pack:
            continue
        Ns = sorted({int(r["N"]) for r in pack})
        ps = sorted({float(r["p_target"]) for r in pack}, reverse=True)
        # Merge profiles across prof_files per (N, pbuf, kind)
        prof_merged = {}
        for pf in prof_files:
            d = np.load(pf)
            for k in d.files:
                if k.endswith("__n"):
                    base = k[:-3]
                    if base not in prof_merged:
                        prof_merged[base] = dict(n=int(d[k][0]), **{kk: d[f"{base}__{kk}"].copy() for kk in ("sum_avgE","sum_avgEn","sum_avgN2","sum_cnt_valid","sum_sE","sum_cnt")})
                    else:
                        prof_merged[base]["n"] += int(d[k][0])
                        for kk in ("sum_avgE","sum_avgEn","sum_avgN2","sum_cnt_valid","sum_sE","sum_cnt"):
                            prof_merged[base][kk] += d[f"{base}__{kk}"]

        def ens_lens(N_val, pbuf, pkind, L_med):
            key = f"N{N_val}_{pbuf}_{pkind}".replace("-", "m").replace("+", "p").replace(".", "d")
            if key not in prof_merged or prof_merged[key]["n"] == 0:
                return {}
            pr = prof_merged[key]
            n_modes = pr["n"]
            rbins = np.arange(0.0, 60.5, 0.5)
            rmid = 0.5 * (rbins[:-1] + rbins[1:])
            rmax = 0.45 * L_med
            valid = (pr["sum_cnt_valid"] > 0) & (rmid <= rmax)
            if not np.any(valid): return {}
            avgEn = np.zeros_like(rmid); avgEn[valid] = pr["sum_avgEn"][valid] / pr["sum_cnt_valid"][valid]
            avgN2 = np.zeros_like(rmid); avgN2[valid] = pr["sum_avgN2"][valid] / pr["sum_cnt_valid"][valid]
            xi1 = np.nan; saw_neg = False
            for i in np.where(valid)[0]:
                if avgEn[i] < 0: saw_neg = True
                elif saw_neg:
                    if i > 0 and avgEn[i-1] < 0:
                        t = -avgEn[i-1] / (avgEn[i] - avgEn[i-1])
                        xi1 = float(rmid[i-1] + t * (rmid[i] - rmid[i-1]))
                    else: xi1 = float(rmid[i])
                    break
            lam = np.cumsum(pr["sum_sE"]) / n_modes
            rm_idx = np.where(rmid <= rmax)[0]
            lam_sub = lam[rm_idx]; rm_sub = rmid[rm_idx]
            xi2 = xi3 = np.nan
            if np.any(lam_sub < 0):
                imin = int(np.argmin(lam_sub))
                xi2 = float(rm_sub[imin])
                after = np.where((np.arange(len(lam_sub)) > imin) & (lam_sub >= 0))[0]
                if len(after) > 0:
                    ia = after[0]
                    if ia > 0 and lam_sub[ia-1] < 0:
                        t = -lam_sub[ia-1] / (lam_sub[ia] - lam_sub[ia-1])
                        xi3 = float(rm_sub[ia-1] + t * (rm_sub[ia] - rm_sub[ia-1]))
                    else: xi3 = float(rm_sub[ia])
            # Cap xi3 if hit box boundary (mark via flag)
            xi3_hit_box = bool(np.isnan(xi3) and np.any(lam_sub < 0))
            mask_pi = valid & (rmid <= 0.38 * L_med)
            xi_pi = np.nan
            if np.any(mask_pi):
                ip = np.where(mask_pi)[0]
                rpow = avgN2[ip] * (rmid[ip] ** (2.0 * (dim - 1)))
                xi_pi = float(rmid[ip[int(np.argmax(rpow))]])
            return dict(n_modes=n_modes, xi1_ens=xi1, xi2_ens=xi2, xi3_ens=xi3, xi3_hit_box=xi3_hit_box, xi_pi_ens=xi_pi)

        tables, fits = {}, {}
        for N in Ns:
            rows_N = []
            for pt in ps:
                pbuf = f"{pt:.0e}"
                pk_sub = [r for r in pack if int(r["N"]) == N and float(r["p_target"]) == pt]
                if not pk_sub: continue
                pk_pd = [r for r in pk_sub if int(r["is_pd"]) == 1]
                L_med = float(np.median(aa.col(pk_pd if pk_pd else pk_sub, "L")))
                dz_med = float(np.median(aa.col(pk_pd, "dz_iso"))) if pk_pd else np.nan
                p_med = float(np.median(aa.col(pk_pd, "p"))) if pk_pd else np.nan
                k_eff = float(np.median(aa.col(pk_pd, "mean_k_eff"))) if pk_pd else np.nan
                w_sc = np.sqrt(k_eff) if k_eff > 0 else 1.0
                rec = dict(
                    N=N, p_target=pt, p=p_med, dz_iso=dz_med, L=L_med,
                    n_pack=len(pk_sub), n_pd=len(pk_pd),
                    frac_conv=float(np.mean(aa.col(pk_sub, "conv"))),
                    max_f_med=float(np.median(aa.col(pk_pd, "max_f"))) if pk_pd else np.nan,
                    eig_res0_med=float(np.median(aa.col(pk_pd, "eig_res0"))) if pk_pd else np.nan,
                    mu=float(np.median(aa.col(pk_pd, "mu"))) if pk_pd else np.nan,
                    mean_k_eff=k_eff,
                    w_ph1=float(np.median(aa.col(pk_pd, "w_ph1"))) if pk_pd else np.nan,
                    w_min_norm=float(np.median(aa.col(pk_pd, "w_min"))) / w_sc if pk_pd else np.nan,
                )
                for kind in ("harm", "quartic", "cubic", "phm"):
                    ms_all = [r for r in modes if int(r["N"])==N and float(r["p_target"])==pt and int(r["mode_idx"])==0 and r["kind"]==kind]
                    ms = [r for r in ms_all if int(r["ok"])==1]
                    rec[f"ok_{kind}0"] = len(ms) / len(ms_all) if ms_all else np.nan
                    if ms:
                        rec[f"w_{kind}0_norm"] = float(np.median(aa.col(ms, "omega"))) / w_sc
                        rec[f"Ne_{kind}0"] = float(np.median(aa.col(ms, "Ne")))
                        rec[f"Ne_{kind}0_mean"] = float(np.mean(aa.col(ms, "Ne")))
                        rec[f"ovh_{kind}0"] = float(np.median(aa.col(ms, "ov_h")))
                        rec[f"ovh_{kind}0_iqr"] = [float(np.percentile(aa.col(ms, "ov_h"), 25)), float(np.percentile(aa.col(ms, "ov_h"), 75))]
                        rec[f"sub_{kind}0"] = float(np.median(aa.col(ms, "sub_proj")))
                        rec[f"dw2_{kind}0"] = float(np.median(aa.col(ms, "dw2_rel")))
                        rec[f"xi1_{kind}0"] = float(np.median(aa.col(ms, "xi1")))
                        rec[f"xi2_{kind}0"] = float(np.median(aa.col(ms, "xi2")))
                        rec[f"xi3_{kind}0"] = float(np.median(aa.col(ms, "xi3")))
                        rec[f"fperp2_{kind}0"] = float(np.median(aa.col(ms, "f_perp2")))
                        rec[f"fnegE_{kind}0"] = float(np.median(aa.col(ms, "f_neg_E")))
                        rec[f"chiNe_{kind}0"] = float(np.median(aa.col(ms, "chi_Ne"))) / k_eff
                        rec[f"eqres_{kind}0"] = float(np.median(aa.col(ms, "eq_res")))
                        spm = aa.col(ms, "spm_ratio")
                        rec[f"spm_{kind}0"] = float(np.nanmedian(spm))
                        rec[f"frac_spm_gt3_{kind}0"] = float(np.nanmean(spm > 3.0))
                        if kind in ("cubic", "phm"):
                            rec[f"ovq_{kind}0"] = float(np.nanmedian(aa.col(ms, "ov_q")))
                        if kind == "quartic":
                            # Kapteijns Eq. (15)-(16) prefactors: f(L) ~ dw2 / w4^2, g(L) ~ (1 - ovh) / w4^4
                            w4 = aa.col(ms, "omega") / w_sc
                            dw2 = aa.col(ms, "dw2_rel")
                            ovh = aa.col(ms, "ov_h")
                            rec["kap_f"] = float(np.nanmedian(dw2 / np.maximum(w4**2, 1e-30)))
                            rec["kap_g"] = float(np.nanmedian((1.0 - ovh) / np.maximum(w4**4, 1e-30)))
                            rec["kap_f_L2"] = rec["kap_f"] / (L_med**2)
                            rec["kap_g_L4"] = rec["kap_g"] / (L_med**4)
                        if kind == "cubic":
                            sc = aa.col(ms, "s_c"); sbp = aa.col(ms, "s_break_pos"); sbpm = aa.col(ms, "s_bp_med")
                            rec["s_c0"] = float(np.nanmedian(sc))
                            rec["s_bp0"] = float(np.nanmedian(sbp))
                            rec["s_bp_med0"] = float(np.nanmedian(sbpm))
                            rec["sc_over_sbp0"] = float(np.nanmedian(sc / sbp))
                            rec["sc_over_sbpmed0"] = float(np.nanmedian(sc / sbpm))
                            rec["sval_over_sc0"] = float(np.nanmedian(aa.col(ms, "s_valid_over_sc")))
                            rec["sval_over_sbp0"] = float(np.nanmedian(aa.col(ms, "s_valid_over_sbp")))
                            rec["n_open_sc0"] = float(np.nanmedian(aa.col(ms, "n_open_at_sc")))
                            rec["n_new_sc0"] = float(np.nanmedian(aa.col(ms, "n_new_at_sc")))
                            rec["dU_err_sc0"] = float(np.nanmedian(aa.col(ms, "dU_rel_err_at_sc")))
                            rec["dU_err_hsc0"] = float(np.nanmedian(aa.col(ms, "dU_rel_err_at_half_sc")))
                            rec["dU_sbp_V3_0"] = float(np.nanmedian(aa.col(ms, "dU_at_sbp_over_V3")))
                # Matched w3/w4
                qmap = {(int(r["seed"]), int(r["mode_idx"])): r for r in modes if int(r["N"])==N and float(r["p_target"])==pt and r["kind"]=="quartic" and int(r["ok"])==1}
                cmap = {(int(r["seed"]), int(r["mode_idx"])): r for r in modes if int(r["N"])==N and float(r["p_target"])==pt and r["kind"]=="cubic" and int(r["ok"])==1}
                r34 = [float(cmap[k]["omega"]) / float(qmap[k]["omega"]) for k in qmap if k in cmap and float(cmap[k]["ov_q"]) > 0.9]
                rec["w3_over_w4"] = float(np.median(r34)) if r34 else np.nan
                rec["w3_over_w4_sq"] = float(np.median([x*x for x in r34])) if r34 else np.nan

                for pkind in ("harm0", "quar0", "cubi0", "phm0", "dip"):
                    el = ens_lens(N, pbuf, pkind, L_med)
                    for ek, ev in el.items():
                        rec[f"{ek}_{pkind}"] = ev

                ds = [r for r in dips if int(r["N"])==N and float(r["p_target"])==pt]
                if ds:
                    rec["n_dip"] = len(ds)
                    rec["w_dip_norm"] = float(np.nanmedian(aa.col(ds, "w_dip"))) / w_sc
                    k1c = aa.col(ds, "w_dip_k1")
                    rec["w_dip_k1_norm"] = float(np.nanmedian(k1c)) / w_sc if np.any(np.isfinite(k1c)) else np.nan
                    rec["Ne_dip"] = float(np.nanmedian(aa.col(ds, "Ne_dip")))
                    rec["xi1_dip"] = float(np.nanmedian(aa.col(ds, "xi1_dip")))
                    okq = aa.col(ds, "ok_q") == 1
                    rec["dip_ok_q"] = float(np.mean(okq))
                    if np.any(okq):
                        sub = [r for r, ok in zip(ds, okq) if ok]
                        rec["w_dip_q_norm"] = float(np.nanmedian(aa.col(sub, "w_q"))) / w_sc
                        rec["Ne_dip_q"] = float(np.nanmedian(aa.col(sub, "Ne_q")))
                        rec["chiNe_dip_q"] = float(np.nanmedian(aa.col(sub, "chiNe_q"))) / k_eff
                        rec["xi1_dip_q"] = float(np.nanmedian(aa.col(sub, "xi1_q")))
                        newq = [r for r in sub if int(r["is_new_q"])==1]
                        nohq = [r for r in sub if r.get("ov_q_q0","") not in ("","nan") and float(r["ov_q_q0"]) < 0.9]
                        rec["frac_halo_q0"] = 1.0 - len(nohq)/len(sub)
                        rec["frac_new_q"] = len(newq)/len(sub)
                        rec["w_dip_q_new_norm"] = float(np.nanmedian(aa.col(newq, "w_q"))) / w_sc if newq else np.nan
                        rec["w_dip_q_nohalo_norm"] = float(np.nanmedian(aa.col(nohq, "w_q"))) / w_sc if nohq else np.nan
                        rec["ov_qc_dip"] = float(np.nanmedian(aa.col(sub, "ov_qc")))
                        rec["ov_qp_dip"] = float(np.nanmedian(aa.col(sub, "ov_qp")))
                    okc = aa.col(ds, "ok_c") == 1
                    if np.any(okc):
                        subc = [r for r, ok in zip(ds, okc) if ok]
                        rec["w_dip_c_norm"] = float(np.nanmedian(aa.col(subc, "w_c"))) / w_sc
                        rec["spm_dip_c"] = float(np.nanmedian(aa.col(subc, "spm_c")))
                        rec["chi_neg_frac_q"] = 0.0
                rows_N.append(rec)
            tables[str(N)] = rows_N
            dz_a = np.array([r["dz_iso"] for r in rows_N])
            p_a = np.array([r["p"] for r in rows_N])
            dz_cut = 0.35 if dim == 2 else 0.85
            mu_mask = np.isfinite(dz_a) & (dz_a > 0) & (dz_a <= dz_cut)
            fN = {}
            def tf(name, x, y, mask=mu_mask):
                if np.sum(mask & np.isfinite(x) & np.isfinite(y) & (x>0) & (y>0)) >= 3:
                    fN[name] = aa.boot_fit(x[mask], y[mask])
            tf("dz_vs_p", p_a, dz_a)
            tf("mu_vs_dz", dz_a, np.array([r["mu"] for r in rows_N]))
            for fld in ["w_dip_norm","w_dip_k1_norm","w_dip_q_norm","w_dip_q_nohalo_norm","w_harm0_norm","w_quartic0_norm","w_cubic0_norm","w_phm0_norm",
                        "Ne_harm0","Ne_quartic0","Ne_cubic0","Ne_phm0","Ne_dip_q","Ne_dip",
                        "xi1_ens_harm0","xi1_ens_quar0","xi1_ens_cubi0","xi1_ens_phm0","xi1_ens_dip",
                        "xi2_ens_harm0","xi2_ens_quar0","xi2_ens_cubi0",
                        "xi3_ens_harm0","xi3_ens_quar0","xi3_ens_cubi0",
                        "xi_pi_ens_quar0","xi_pi_ens_cubi0",
                        "s_c0","s_bp0","s_bp_med0","chiNe_quartic0","spm_cubic0"]:
                yv = np.array([r.get(fld, np.nan) for r in rows_N])
                tf(f"{fld}_vs_dz", dz_a, yv)
                if "xi" in fld or "Ne" in fld:
                    tf(f"{fld}_vs_p", p_a, yv)
            fits[str(N)] = fN

        # Hybridization bins (p <= 1e-2, all modes m=0,1,2)
        hyb_edges = [0.0, 0.5, 0.8, 1.0, 1.25, 1.6, 2.5, 100.0]
        hyb_bins = {}
        hmap = {(int(r["N"]), int(r["seed"]), float(r["p_target"]), int(r["mode_idx"])): float(r["Ne"])
                for r in modes if r["kind"]=="harm" and int(r["ok"])==1}
        for kind in ("quartic", "cubic", "phm"):
            sub = [r for r in modes if r["kind"]==kind and int(r["ok"])==1 and float(r["p_target"])<=1e-2]
            if not sub: continue
            wr = aa.col(sub, "w_over_wph1"); ovh = aa.col(sub, "ov_h"); subp = aa.col(sub, "sub_proj")
            ner = np.array([float(r["Ne"]) / hmap.get((int(r["N"]),int(r["seed"]),float(r["p_target"]),int(r["mode_idx"])), np.nan) for r in sub])
            bl = []
            for lo, hi in zip(hyb_edges[:-1], hyb_edges[1:]):
                bm = (wr >= lo) & (wr < hi)
                if np.sum(bm) < 4: continue
                bl.append(dict(w_lo=lo, w_hi=hi, n=int(np.sum(bm)),
                               ov_h=float(np.median(ovh[bm])),
                               ov_h_iqr=[float(np.percentile(ovh[bm],25)), float(np.percentile(ovh[bm],75))],
                               sub_proj=float(np.median(subp[bm])),
                               Ne_ratio=float(np.nanmedian(ner[bm]))))
            hyb_bins[kind] = bl

        out[label] = dict(dim=dim, alpha=alpha, Ns=Ns, pressures=ps, tables=tables, fits=fits, hyb_bins=hyb_bins)

    sb_path = os.path.join(data_dir, "spring_bias_2d4k.csv")
    if os.path.exists(sb_path):
        out["SpringBias_2D_4096"] = analyze_spring_bias(sb_path)
    return out

def pretty(out):
    for label, s in out.items():
        if label == "SpringBias_2D_4096":
            print(f"\n==================== {label} ====================")
            print("pt       dz_iso  w_min    n_q  w_q_raw  w_q_unb  Ne_q   xi1_q  ov_unb  n_c  w_c_raw  w_c_unb  Ne_c   xi1_c  ov_unb_c")
            for r in s["table"]:
                def g(k, f="{:.3g}"): v=r.get(k,np.nan); return (f.format(v) if np.isfinite(v) else "-").ljust(8)
                print(f"{r['pt']:<8.0e} {r['dz_iso']:<7.4f} {g('w_min','{:.2e}')} {r['n_q']:<4d} {g('w_q_raw','{:.2e}')} {g('w_q_unb','{:.2e}')} {g('Ne_q_raw','{:.1f}')} {g('xi1_q_raw','{:.2f}')} {g('ov_unb_q','{:.3f}')} {r['n_c']:<4d} {g('w_c_raw','{:.2e}')} {g('w_c_unb','{:.2e}')} {g('Ne_c_raw','{:.1f}')} {g('xi1_c_raw','{:.2f}')} {g('ov_unb_c','{:.3f}')}")
            for fk, fv in s["fits"].items():
                print(f"  {fk:<24s}: {fv['slope']:+.3f} ± {fv['se']:.3f} CI={fv['ci95'][0]:+.3f}..{fv['ci95'][1]:+.3f} R2={fv['r2']:.4f} (n={fv['n']})")
            continue
        print(f"\n==================== {label} (d={s['dim']}, alpha={s['alpha']}) ====================")
        for Ns, rows in s["tables"].items():
            print(f"\n--- N={Ns} ---")
            print("pt       dz_iso  pd/tot w_h0_n   w_q0_n   w_c0_n   w_dip_n  w_k1_n   ovh_q0  ovh_c0  ovq_c0  ovq_p0  sub_q0  w3/w4  Ne_h0   Ne_q0   xi1e_h  xi1e_q  xi1e_c  xi3e_q  xipie_q spm_c0  chiNe_q sc/sbp  sc/sbpm dUerr_sc")
            for r in rows:
                def g(k, f="{:.3g}"): v=r.get(k,np.nan); return (f.format(v) if np.isfinite(v) else "-").ljust(7)
                print(f"{r['p_target']:<8.0e} {r['dz_iso']:<7.4f} {r['n_pd']:>2d}/{r['n_pack']:<3d} "
                      f"{g('w_harm0_norm','{:.2e}')} {g('w_quartic0_norm','{:.2e}')} {g('w_cubic0_norm','{:.2e}')} "
                      f"{g('w_dip_norm','{:.2e}')} {g('w_dip_k1_norm','{:.2e}')} "
                      f"{g('ovh_quartic0','{:.4f}')} {g('ovh_cubic0','{:.4f}')} {g('ovq_cubic0','{:.4f}')} {g('ovq_phm0','{:.4f}')} {g('sub_quartic0','{:.4f}')} {g('w3_over_w4','{:.3f}')} "
                      f"{g('Ne_harm0','{:.1f}')} {g('Ne_quartic0','{:.1f}')} "
                      f"{g('xi1_ens_harm0','{:.2f}')} {g('xi1_ens_quar0','{:.2f}')} {g('xi1_ens_cubi0','{:.2f}')} {g('xi3_ens_quar0','{:.2f}')} {g('xi_pi_ens_quar0','{:.2f}')} "
                      f"{g('spm_cubic0','{:.3f}')} {g('chiNe_quartic0','{:.2f}')} {g('sc_over_sbp0','{:.1f}')} {g('sc_over_sbpmed0','{:.2f}')} {g('dU_err_sc0','{:.1f}')}")
            print(f"Fits (N={Ns}):")
            for fk, fv in s["fits"][Ns].items():
                print(f"  {fk:<28s}: {fv['slope']:+.3f} ± {fv['se']:.3f} CI=[{fv['ci95'][0]:+.3f},{fv['ci95'][1]:+.3f}] R2={fv['r2']:.4f} (n={fv['n']})")
        for kind in ("quartic", "cubic", "phm"):
            if kind in s["hyb_bins"]:
                print(f"Hybridization ({kind}, p<=1e-2):")
                for b in s["hyb_bins"][kind]:
                    print(f"  w2/wph1 [{b['w_lo']:.2f},{b['w_hi']:.2f}): n={b['n']:<4d} ov_h={b['ov_h']:.4f} IQR={b['ov_h_iqr'][0]:.3f}..{b['ov_h_iqr'][1]:.3f} sub={b['sub_proj']:.4f} Ne/Ne2={b['Ne_ratio']:.3f}")

if __name__ == "__main__":
    dd = sys.argv[1] if len(sys.argv) > 1 else os.path.join(WORKDIR, "data")
    out = run_merged(dd)
    pretty(out)
    with open(os.path.join(dd, "final_summary.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {os.path.join(dd, 'final_summary.json')}")
