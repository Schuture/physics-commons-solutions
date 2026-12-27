"""Targeted follow-up verification checks for PC-015416:
1. Verify Zha_2021 s25 PT spike is physical (smooth multi-ms burst vs NaN/glitch).
2. Test single-feature OOD behavior for 2015-vs-3D survivors and reference features.
3. Check differential sign consistency of (soft - stiff) across OC13, Nakazato, and SK15.
4. Verify Network Asimov scaling analytically (HK d^-2 vs IceCube d^-4).
5. Check SK 22.5 kt (fiducial) vs 32 kt (Table 1 benchmark) d_max scaling.
6. Audit Nakazato alpha_x median/L-weighted mean vs 0.10 s snapshot.
7. Check resolution-folded pooled HK E_std_over_mean (with 2015-vs-3D shift).
8. Flavor-resolved <E>, L, alpha diagnosis of OC13 vs OC15 vs Walk_2019 on s40.
9. Unknown-ordering vs known-ordering template-matching MC at 10 & 20 kpc.
10. Raw 24-group simulated spectra vs pinched-FD across Unosc/NMO/IMO for LS220 & HShen.
11. Finite-MC verification of IceCube (rate-only) & 4-detector Network at 10-50 kpc.
12. Window-cutoff (t_end = 0.40, 0.45, 0.50 s) & bounce-time offset (dt0 = -10..+10 ms) robustness.
"""
from __future__ import annotations
import json
import os
import tarfile
import numpy as np
from loaders import (
    CCSN_ROOT, NeutrinoModel,
    load_oconnor2013, load_oconnor2015, load_nakazato2013_bh,
    load_zha2021, load_warren2020_failed, load_sukhbold2015,
    load_walk2019, load_fornax2024,
)
from analyze_degeneracy import extract_features, _build_template, wmean_win, poisson_deviance_profile
from detectors import (
    compute_differential_rate, apply_energy_resolution,
    sigma_ibd_cm2, DELTA_NP, msw_survival, DETECTORS,
)

OUT_DIR = os.path.dirname(os.path.abspath(__file__))


def main():
    oc_ls = load_oconnor2013("LS220")
    oc_hs = load_oconnor2013("HShen")
    oc15 = load_oconnor2015()
    nk = load_nakazato2013_bh()
    zha = load_zha2021()
    sk15 = load_sukhbold2015()
    walk = load_walk2019()
    fx = load_fornax2024(["12.25", "14"])

    # 1. Inspect Zha_2021 s25 around peak L_nuebar
    s25 = [m for m in zha if m.progenitor == "s25"][0]
    post = s25.t > 0.10
    ipk = int(np.where(post)[0][np.argmax(s25.L["nuebar"][post])])
    print("=== [1] Zha_2021 s25 L_nuebar around post-0.1s peak ===")
    print(f"  t_peak={s25.t[ipk]:.4f} s, L_peak={s25.L['nuebar'][ipk]/1e51:.2f} B/s, t_end={s25.t[-1]:.4f} s, median(t>0.1)={np.median(s25.L['nuebar'][post])/1e51:.2f} B/s")
    for dt in (-0.05, -0.01, -0.002, 0.0, 0.002, 0.01, 0.05, 0.20):
        j = int(np.argmin(np.abs(s25.t - (s25.t[ipk] + dt))))
        print(f"    t={s25.t[j]:.4f}s: Lb={s25.L['nuebar'][j]/1e51:6.2f} B/s, Lx={s25.L['nux'][j]/1e51:6.2f} B/s, Eb={s25.E['nuebar'][j]:.2f} MeV")
    # Also check how many Zha21 models show PT spike > 1.5x median on t>0.1s & duration
    zha_pt = []
    for m in zha:
        p = m.t > 0.10
        lb = m.L["nuebar"][p]
        med = float(np.median(lb))
        mx = float(np.max(lb))
        zha_pt.append({"prog": m.progenitor, "t_bh": round(float(m.t[-1]), 3), "med_B_s": round(med/1e51, 2), "max_B_s": round(mx/1e51, 2), "ratio": round(mx/med, 2)})

    # 2. Single-feature OOD test for 2015-vs-3D survivors & previously highlighted features
    print("\n=== [2] Single-feature OOD test (OC13-trained threshold) for 2015-vs-3D survivors & checks ===")
    survivors = [
        ("Unosc", "dlnE_dlnR_IBD"),
        ("NMO", "N_IC_over_IBD"),
        ("NMO", "E_IBD_400"),
        ("NMO", "E_IBD_all"),
        ("NMO", "E_std_over_mean"),
        ("IMO", "E_IBD_100"),
        ("IMO", "E_IBD_200"),
        ("IMO", "w_burst_DUNE"),
    ]
    surv_out = {}
    for ord_name, fn in survivors:
        vals_ls = np.array([extract_features(m, ord_name)[fn] for m in oc_ls])
        vals_hs = np.array([extract_features(m, ord_name)[fn] for m in oc_hs])
        thr = 0.5 * (np.median(vals_ls) + np.median(vals_hs))
        ls_higher = np.median(vals_ls) > np.median(vals_hs)
        print(f"  [{ord_name}] {fn}: OC13 LS220 med={np.median(vals_ls):.4f} [{vals_ls.min():.4f},{vals_ls.max():.4f}], HShen med={np.median(vals_hs):.4f} [{vals_hs.min():.4f},{vals_hs.max():.4f}], thr={thr:.4f}")
        rows = {}
        for m in [oc15] + walk[:3] + fx + [nk[1], nk[2]] + sk15:
            v = extract_features(m, ord_name, t_end=0.45)[fn]
            pred = "LS220" if ((v > thr) == ls_higher) else "HShen"
            rows[m.name] = {"eos": m.eos, "val": round(float(v), 4), "pred": pred}
            print(f"    {m.name:26s} ({m.eos:7s}): {v:.4f} -> {pred}")
        surv_out[f"{ord_name}:{fn}"] = {"oc13_ls_med": float(np.median(vals_ls)), "oc13_hs_med": float(np.median(vals_hs)), "ood": rows}

    # 3. Differential EOS-shift sign consistency on common window [0.01, 0.34] s!
    print("\n=== [3] Same-code differential EOS shifts (soft - stiff) on common [0.01, 0.34] s (NMO) ===")
    nk_ls, nk_sh, nk_tg = nk[0], nk[1], nk[2]
    oc30_ls = [m for m in oc_ls if m.progenitor == "s30"][0]
    oc30_hs = [m for m in oc_hs if m.progenitor == "s30"][0]
    oc40_ls = [m for m in oc_ls if m.progenitor == "s40"][0]
    oc40_hs = [m for m in oc_hs if m.progenitor == "s40"][0]
    pairs_diff = [
        ("OC13_s30 (LS-HS)", oc30_ls, oc30_hs, 0.34),
        ("OC13_s40 (LS-HS)", oc40_ls, oc40_hs, 0.34),
        ("NK_s30   (LS-Sh)", nk_ls, nk_sh, 0.34),
        ("NK_s30   (Tg-Sh)", nk_tg, nk_sh, 0.34),
        ("SK15_s27 (LS-SF)", sk15[0], sk15[1], 0.34),
    ]
    diff_feats = ("N_IBD_200", "E_IBD_100", "E_IBD_200", "E_std_over_mean", "N_IC_over_IBD", "N_DUNE_over_IBD", "E_DUNE_over_IBD", "w_burst_DUNE")
    diff_out = {}
    hdr = f"  {'Pair':18s} " + " ".join(f"{f[:9]:>9s}" for f in diff_feats)
    print(hdr)
    for label, m1, m2, te in pairs_diff:
        f1 = extract_features(m1, "NMO", t_end=te)
        f2 = extract_features(m2, "NMO", t_end=te)
        # relative % diff
        dmap = {f: (f1[f] - f2[f]) / max(abs(0.5 * (f1[f] + f2[f])), 1e-12) * 100.0 for f in diff_feats}
        diff_out[label] = {f: round(dmap[f], 2) for f in diff_feats}
        print(f"  {label:18s} " + " ".join(f"{dmap[f]:+8.2f}%" for f in diff_feats))

    # 4. Also check differential sign consistency in Unosc and IMO for key features
    diff_out_ord = {}
    for ord_name in ("Unosc", "IMO"):
        diff_out_ord[ord_name] = {}
        print(f"\n  [{ord_name}] relative % (soft - stiff) on [0.01, 0.34] s:")
        for label, m1, m2, te in pairs_diff[:4]:
            f1 = extract_features(m1, ord_name, t_end=te)
            f2 = extract_features(m2, ord_name, t_end=te)
            dmap = {f: round((f1[f] - f2[f]) / max(abs(0.5 * (f1[f] + f2[f])), 1e-12) * 100.0, 2) for f in diff_feats}
            diff_out_ord[ord_name][label] = dmap
            print(f"  {label:18s} " + " ".join(f"{dmap[f]:+8.2f}%" for f in diff_feats))

    # 5. Analytic check of Network d_max (HK ~ d^-2, IceCube ~ d^-4)
    r = json.load(open(os.path.join(OUT_DIR, "results.json")))
    print("\n=== [4] Network vs individual detectors @ 10, 30, 50 kpc (NMO, free-d) ===")
    for d in (10.0, 30.0, 50.0):
        vals = {}
        for dn in ("HK", "JUNO", "DUNE", "IceCube", "Network"):
            c = [x["med_dC"] for x in r["analysis_b"]["reach"][dn]["free_d_NMO"]["curve"] if x["d_kpc"] == d][0]
            vals[dn] = c
        s_ind = vals["HK"] + vals["JUNO"] + vals["DUNE"] + vals["IceCube"]
        print(f"  d={d:4.0f} kpc: HK={vals['HK']:6.1f} + JU={vals['JUNO']:5.1f} + DU={vals['DUNE']:4.1f} + IC={vals['IceCube']:6.1f} = {s_ind:6.1f}  (Network={vals['Network']:6.1f})")

    # 6. Note SK 22.5 kt scaling check
    sk32 = r["analysis_b"]["reach"]["SK"]["free_d_NMO"]["dmax_3sig_median"]
    print(f"\n=== [5] SK 32 kt -> SK 22.5 kt fiducial scaling (NMO free-d): {sk32} * sqrt(22.5/32) = {sk32*np.sqrt(22.5/32):.1f} kpc ===")

    # 7. Nakazato alpha_x audit on [0.01, 0.34] s (correcting snapshot vs median/L-weighted mean)
    print("\n=== [6] Nakazato_2013/2015/2021 alpha_x on [0.01, 0.34] s ===")
    nk_ax = {}
    for m in nk:
        mk = (m.t >= 0.01) & (m.t <= 0.34)
        ax = m.alpha["nux"][mk]; lx = m.L["nux"][mk]
        nk_ax[m.name] = {
            "median": round(float(np.median(ax)), 3),
            "L_weighted_mean": round(float(np.trapezoid(lx * ax, m.t[mk]) / np.trapezoid(lx, m.t[mk])), 3),
            "snapshot_0.10s": round(float(np.interp(0.10, m.t, m.alpha["nux"])), 3),
        }
        print(f"  {m.name:22s}: med={nk_ax[m.name]['median']:.3f}, L-wmean={nk_ax[m.name]['L_weighted_mean']:.3f}, at 0.10s={nk_ax[m.name]['snapshot_0.10s']:.3f}")

    # 8. Exact resolution-folded pooled HK histogram E_std_over_mean on [0.10, 0.45] s + finite-Poisson MC
    print("\n=== [7] Pooled resolution-folded HK E_std_over_mean on [0.10, 0.45] s (NMO, e_max=200) ===")
    e_obs_c = np.linspace(3.75, 130.0, 253)
    de_obs = e_obs_c[1] - e_obs_c[0]

    def hk_pooled_ratio(m, d_kpc=10.0, rng_obj=None):
        res_d = compute_differential_rate(m, "HK", "NMO", d_kpc, n_e=400, e_max=200.0)
        _, dro = apply_energy_resolution(res_d["dRdE"], res_d["E_det"], "HK", E_obs=e_obs_c)
        dro = dro * (e_obs_c >= DETECTORS["HK"].e_pos_thresh)[None, :]
        mk = (res_d["t"] >= 0.10) & (res_d["t"] <= 0.45)
        mu_e = np.trapezoid(dro[mk], res_d["t"][mk], axis=0) * de_obs
        if rng_obj is not None:
            w = rng_obj.poisson(mu_e).astype(float)
        else:
            w = mu_e
        tot = float(np.sum(w))
        if tot <= 0:
            return 0.0
        mu1 = float(np.sum(w * e_obs_c) / tot)
        sd = float(np.sqrt(max(np.sum(w * (e_obs_c - mu1) ** 2) / tot, 0.0)))
        return sd / mu1

    vals_ls_hk = [hk_pooled_ratio(m) for m in oc_ls]
    vals_hs_hk = [hk_pooled_ratio(m) for m in oc_hs]
    d_eos_hk = float(np.median(np.array(vals_ls_hk) - np.array(vals_hs_hk)))
    v_oc40 = hk_pooled_ratio([m for m in oc_ls if m.progenitor == "s40"][0])
    v_oc15 = hk_pooled_ratio(oc15)
    v_walk = [hk_pooled_ratio(m) for m in walk[:3]]
    v_nktg = hk_pooled_ratio(nk[2])
    v_nksh = hk_pooled_ratio(nk[1])
    d_gr1d_hk = abs(v_oc40 - v_oc15)
    d_15v3d_hk = max(abs(v_oc15 - vw) for vw in v_walk)
    rng_hk = np.random.default_rng(2026)
    s20_ls = [m for m in oc_ls if m.progenitor == "s20"][0]
    mc_hk = {}
    for d_kpc in (5.0, 10.0):
        draws = np.array([hk_pooled_ratio(s20_ls, d_kpc=d_kpc, rng_obj=rng_hk) for _ in range(500)])
        mc_hk[f"{d_kpc:.0f}kpc"] = {
            "mean": round(float(draws.mean()), 5),
            "std": round(float(draws.std(ddof=1)), 5),
            "sigma_sep": round(abs(d_eos_hk) / float(draws.std(ddof=1)), 2),
        }
    hk_pooled_out = {
        "med_dEOS_2013": round(d_eos_hk, 5),
        "OC13_s40_LS220": round(v_oc40, 5),
        "OC15_s40_LS220": round(v_oc15, 5),
        "Walk19_s40_LS220": [round(x, 5) for x in v_walk],
        "NK_Togashi": round(v_nktg, 5),
        "NK_Shen": round(v_nksh, 5),
        "d_GR1D_13v15": round(d_gr1d_hk, 5),
        "d_15v3D": round(d_15v3d_hk, 5),
        "snr_vs_GR1D_13v15": round(abs(d_eos_hk) / max(d_gr1d_hk, 1e-30), 2),
        "snr_vs_15v3D": round(abs(d_eos_hk) / max(d_15v3d_hk, 1e-30), 2),
        "mc_s20_LS220": mc_hk,
    }
    print(f"  |dEOS_13|={abs(d_eos_hk):.5f}, d_13v15={d_gr1d_hk:.5f} ({hk_pooled_out['snr_vs_GR1D_13v15']:.2f}x), d_15v3D={d_15v3d_hk:.5f} ({hk_pooled_out['snr_vs_15v3D']:.2f}x), NK_Tg={v_nktg:.5f} vs NK_Sh={v_nksh:.5f}")
    print(f"  MC s20 LS220: 10kpc std={mc_hk['10kpc']['std']:.5f} ({mc_hk['10kpc']['sigma_sep']:.2f}s), 5kpc std={mc_hk['5kpc']['std']:.5f} ({mc_hk['5kpc']['sigma_sep']:.2f}s)")

    # Print LOPO / AUC / overlap stats for E_std_over_mean [NMO] directly from results.json
    estd_a = [x for x in r["analysis_a"]["NMO"]["single"] if x["feature"] == "E_std_over_mean"][0]
    estd_c = [x for x in r["analysis_c"]["NMO"] if x["feature"] == "E_std_over_mean"][0]
    print(f"  results.json E_std_over_mean [NMO]: D_M={estd_a['mahalanobis']:.3f}, acc={estd_a['lopo_acc']:.3f}, auc={estd_a['lopo_auc']:.3f}, ov={estd_a['overlap_1d']:.3f}, SNR_13v15={estd_c['snr_vs_GR1D_13v15']:.2f}x, SNR_15v3D={estd_c['snr_vs_15v3D']:.2f}x")

    # 9. Flavor-resolved physical diagnosis of OC13 vs OC15 vs Walk_2019 (s40 LS220)
    print("\n=== [8] Flavor-resolved <E>, L, alpha on early [0.08,0.12] s and late [0.35,0.45] s (s40) ===")
    oc40_ls_m = [m for m in oc_ls if m.progenitor == "s40"][0]
    oc40_hs_m = [m for m in oc_hs if m.progenitor == "s40"][0]
    def flav_win(m, t0, t1):
        tg = np.linspace(t0, t1, 50)
        res_f = {}
        for fl in ("nue", "nuebar", "nux"):
            Lv = np.interp(tg, m.t, m.L[fl])
            Ev = np.interp(tg, m.t, m.E[fl])
            Av = np.interp(tg, m.t, m.alpha[fl])
            res_f[fl] = {
                "L_B_s": round(float(np.mean(Lv) / 1e51), 2),
                "E_MeV": round(float(np.sum(Lv * Ev) / np.sum(Lv)), 2),
                "alpha": round(float(np.sum(Lv * Av) / np.sum(Lv)), 2),
            }
        return res_f
    flavor_diag = {}
    for wlbl, t0w, t1w in (("early_0.08_0.12", 0.08, 0.12), ("late_0.35_0.45", 0.35, 0.45)):
        flavor_diag[wlbl] = {}
        for mlbl, mod in (("OC13_s40_LS220", oc40_ls_m), ("OC13_s40_HShen", oc40_hs_m), ("OC15_s40_LS220", oc15), ("Walk19_s40_dir1", walk[0])):
            st = flav_win(mod, t0w, t1w)
            flavor_diag[wlbl][mlbl] = st
            print(f"  {wlbl} {mlbl:16s}: nuebar(E={st['nuebar']['E_MeV']:5.2f}, a={st['nuebar']['alpha']:.2f}) | nux(E={st['nux']['E_MeV']:5.2f}, a={st['nux']['alpha']:.2f})")

    # 10. Unknown-ordering template-matching MC at 10 and 20 kpc (free d, all 32x2 models)
    print("\n=== [9] Unknown-ordering vs known-ordering template-matching MC at 10 & 20 kpc (free d) ===")
    t_edges = np.linspace(0.01, 0.45, 19)
    det_e = {
        "SK": np.linspace(3.0, 99.0, 33),
        "HK": np.linspace(3.0, 99.0, 33),
        "JUNO": np.linspace(1.5, 99.5, 50),
        "DUNE": np.linspace(5.0, 101.0, 33),
    }
    unk_ord_mc = {}
    for det_i, dn in enumerate(("SK", "JUNO", "HK", "DUNE")):
        T_d, logP_d = {}, {}
        for o in ("NMO", "IMO"):
            for eos, ml in (("LS220", oc_ls), ("HShen", oc_hs)):
                M = np.maximum(np.array([_build_template(m, dn, o, 10.0, t_edges, det_e[dn], "time_energy") for m in ml]), 1e-30)
                T_d[(o, eos)] = M
                logP_d[(o, eos)] = np.log(M / M.sum(axis=1, keepdims=True))
        logP_ls_both = np.vstack([logP_d[("NMO", "LS220")], logP_d[("IMO", "LS220")]])
        logP_hs_both = np.vstack([logP_d[("NMO", "HShen")], logP_d[("IMO", "HShen")]])
        rng_u = np.random.default_rng(8800 + det_i)
        unk_ord_mc[dn] = {}
        for d_kpc in (10.0, 20.0):
            sc = (10.0 / d_kpc) ** 2
            for true_o in ("NMO", "IMO"):
                ak, au, aul = [], [], []
                for p in range(32):
                    idx_lo = [q for q in range(32) if q != p] + [32 + q for q in range(32) if q != p]
                    for is_ls in (True, False):
                        mu = T_d[(true_o, "LS220" if is_ls else "HShen")][p] * sc
                        k = rng_u.poisson(mu[None, :], size=(500, mu.shape[0]))
                        sgn = 1.0 if is_ls else -1.0
                        ak.append(float(np.mean(sgn * (np.max(k @ logP_d[(true_o, "LS220")].T, axis=1) - np.max(k @ logP_d[(true_o, "HShen")].T, axis=1)) > 0)))
                        au.append(float(np.mean(sgn * (np.max(k @ logP_ls_both.T, axis=1) - np.max(k @ logP_hs_both.T, axis=1)) > 0)))
                        aul.append(float(np.mean(sgn * (np.max(k @ logP_ls_both[idx_lo].T, axis=1) - np.max(k @ logP_hs_both[idx_lo].T, axis=1)) > 0)))
                key = f"{true_o}_{d_kpc:.0f}kpc"
                unk_ord_mc[dn][key] = {
                    "known_in_bank": round(float(np.mean(ak)), 4),
                    "unkOrd_in_bank": round(float(np.mean(au)), 4),
                    "unkOrd_lopo_bank": round(float(np.mean(aul)), 4),
                }
                print(f"  {dn:4s} {key:10s}: known={np.mean(ak):.4f}, unkOrd_in={np.mean(au):.4f}, unkOrd_LOPO={np.mean(aul):.4f}")

    # 11. Raw 24-group simulated spectra vs pinched-FD across Unosc/NMO/IMO for LS220 & HShen
    print("\n=== [10] Raw 24-group simulated spectra vs pinched-FD (LS220 & HShen, Unosc/NMO/IMO) ===")
    oc_map = {"LS220": {m.progenitor: m for m in oc_ls}, "HShen": {m.progenitor: m for m in oc_hs}}
    raw_osc_check = {}
    for ord_name in ("Unosc", "NMO", "IMO"):
        _, pbar = msw_survival(ord_name)
        ju_n = DETECTORS["JUNO"].n_targets
        eth = DETECTORS["JUNO"].e_pos_thresh
        raw_osc_check[ord_name] = {}
        for prog in ("s12", "s20", "s40"):
            vals = {}
            for eos in ("LS220", "HShen"):
                tar_path = os.path.join(CCSN_ROOT, "OConnor_2013", f"{eos}_timeseries_spectra.tar.gz")
                with tarfile.open(tar_path, "r:gz") as tf:
                    txt = tf.extractfile(f"{prog}_{eos}_timeseries_spectra.dat").read().decode("ascii")
                lines = [l.strip() for l in txt.splitlines() if l.strip()]
                times_r, rates_r, ems_r = [], [], []
                ii = 0
                while ii < len(lines):
                    tv = float(lines[ii])
                    blk = np.array([[float(x) for x in lines[ii + 1 + g].split()] for g in range(24)])
                    ii += 25
                    if 0.0 <= tv <= 0.46:
                        E_g = blk[:, 0]
                        dE_g = np.zeros_like(E_g); dE_g[0] = 1.0; dE_g[1] = 1.0
                        for g in range(2, 24):
                            dE_g[g] = 2.0 * (E_g[g] - np.sum(dE_g[:g]))
                        # Column 4 in OConnor_2013 spectra is 4-flavor sum; divide by 4 for single nu_x
                        phi_g = pbar * blk[:, 2] + (1.0 - pbar) * (blk[:, 3] * 0.25)
                        ep_g = np.maximum(E_g - DELTA_NP, 0.0)
                        dr_g = ju_n * phi_g * sigma_ibd_cm2(E_g) * (ep_g >= eth) * dE_g
                        rt_g = float(np.sum(dr_g))
                        times_r.append(tv); rates_r.append(rt_g)
                        ems_r.append(float(np.sum(dr_g * ep_g) / max(rt_g, 1e-30)))
                times_r = np.array(times_r); rates_r = np.array(rates_r); ems_r = np.array(ems_r)
                r100 = wmean_win(times_r, rates_r, ems_r, 0.08, 0.12)
                r400 = wmean_win(times_r, rates_r, ems_r, 0.35, 0.45)
                ju_p = compute_differential_rate(oc_map[eos][prog], "JUNO", ord_name, 10.0, n_e=400, e_max=200.0)
                p100 = wmean_win(ju_p["t"], ju_p["R"], ju_p["E_mean"], 0.08, 0.12)
                p400 = wmean_win(ju_p["t"], ju_p["R"], ju_p["E_mean"], 0.35, 0.45)
                vals[eos] = (r100, p100, r400, p400)
            row_o = {
                "E100_LS_pinched": round(vals["LS220"][1], 3),
                "E100_LS_raw": round(vals["LS220"][0], 3),
                "E100_LS_rel_pct": round((vals["LS220"][1] - vals["LS220"][0]) / vals["LS220"][0] * 100.0, 2),
                "dEOS_E100_pinched": round(vals["LS220"][1] - vals["HShen"][1], 3),
                "dEOS_E100_raw": round(vals["LS220"][0] - vals["HShen"][0], 3),
                "E400_LS_pinched": round(vals["LS220"][3], 3),
                "E400_LS_raw": round(vals["LS220"][2], 3),
                "E400_LS_rel_pct": round((vals["LS220"][3] - vals["LS220"][2]) / vals["LS220"][2] * 100.0, 2),
                "dEOS_E400_pinched": round(vals["LS220"][3] - vals["HShen"][3], 3),
                "dEOS_E400_raw": round(vals["LS220"][2] - vals["HShen"][2], 3),
            }
            raw_osc_check[ord_name][prog] = row_o
            print(f"  {ord_name:5s} {prog}: E100 rel={row_o['E100_LS_rel_pct']:+.2f}% dEOS={row_o['dEOS_E100_pinched']:.3f}(raw {row_o['dEOS_E100_raw']:.3f}) | E400 rel={row_o['E400_LS_rel_pct']:+.2f}% dEOS={row_o['dEOS_E400_pinched']:.3f}(raw {row_o['dEOS_E400_raw']:.3f})")

    # 12. Finite-MC verification of IceCube (rate-only) & 4-detector Network (free d, 4 representative progenitors)
    print("\n=== [11] Finite-MC verification of IceCube & 4-detector Network (s12,s20,s30,s40, free d) ===")
    dt_bin = t_edges[1] - t_edges[0]
    def ic_deadtime(mu_raw):
        r_dom = mu_raw / (dt_bin * 5160.0)
        return mu_raw * 0.87 / (1.0 + r_dom * 250e-6)
    rng_net = np.random.default_rng(98765)
    net_ic_mc = {}
    for ord_name in ("NMO", "IMO"):
        T10_n = {}
        for dn in ("HK", "JUNO", "DUNE", "IceCube"):
            for eos, ml in (("LS220", oc_ls), ("HShen", oc_hs)):
                e_e = det_e["HK"] if dn == "IceCube" else det_e[dn]
                T10_n[(dn, eos)] = np.array([
                    _build_template(m, dn, ord_name, 10.0, t_edges, e_e, "time_energy", icecube_raw=(dn == "IceCube"))
                    for m in ml
                ])
        net_ic_mc[ord_name] = {}
        b_ic = np.full(18, DETECTORS["IceCube"].r_bkg * dt_bin)
        for d_kpc in (10.0, 20.0, 30.0, 50.0):
            sc = (10.0 / d_kpc) ** 2
            ic_ls = ic_deadtime(T10_n[("IceCube", "LS220")] * sc)
            ic_hs = ic_deadtime(T10_n[("IceCube", "HShen")] * sc)
            dcs_ic, corr_ic = [], 0
            for p in (0, 8, 18, 23):
                for _ in range(30):
                    k = rng_net.poisson(ic_ls[p] + b_ic)
                    c_l = min(poisson_deviance_profile(k, ic_ls[q], b_ic, True) for q in range(32))
                    c_h = min(poisson_deviance_profile(k, ic_hs[q], b_ic, True) for q in range(32))
                    dcs_ic.append(c_h - c_l)
                    if c_h > c_l:
                        corr_ic += 1
            as_ic = [min(poisson_deviance_profile(ic_ls[p] + b_ic, ic_hs[q], b_ic, True) for q in range(32)) for p in (0, 8, 18, 23)]
            net_ls = np.hstack([T10_n[("HK", "LS220")] * sc, T10_n[("JUNO", "LS220")] * sc, T10_n[("DUNE", "LS220")] * sc, ic_ls])
            net_hs = np.hstack([T10_n[("HK", "HShen")] * sc, T10_n[("JUNO", "HShen")] * sc, T10_n[("DUNE", "HShen")] * sc, ic_hs])
            b_net = np.concatenate([np.zeros(net_ls.shape[1] - 18), b_ic])
            dcs_net, corr_net = [], 0
            for p in (0, 8, 18, 23):
                for _ in range(25):
                    k = rng_net.poisson(net_ls[p] + b_net)
                    c_l = min(poisson_deviance_profile(k, net_ls[q], b_net, True) for q in range(32))
                    c_h = min(poisson_deviance_profile(k, net_hs[q], b_net, True) for q in range(32))
                    dcs_net.append(c_h - c_l)
                    if c_h > c_l:
                        corr_net += 1
            as_net = [min(poisson_deviance_profile(net_ls[p] + b_net, net_hs[q], b_net, True) for q in range(32)) for p in (0, 8, 18, 23)]
            net_ic_mc[ord_name][f"{d_kpc:.0f}kpc"] = {
                "IceCube_P_corr": round(corr_ic / 120.0, 3),
                "IceCube_MC_med_dC": round(float(np.median(dcs_ic)), 1),
                "IceCube_Asimov_med_dC": round(float(np.median(as_ic)), 1),
                "Network_P_corr": round(corr_net / 100.0, 3),
                "Network_P_ge_3sig": round(float(np.mean(np.array(dcs_net) >= 9.0)), 3),
                "Network_MC_med_dC": round(float(np.median(dcs_net)), 1),
                "Network_Asimov_med_dC": round(float(np.median(as_net)), 1),
            }
            print(f"  {ord_name} @{d_kpc:2.0f}kpc | IC: P_corr={corr_ic/120:.3f} MC={np.median(dcs_ic):5.1f} vs Asim={np.median(as_ic):5.1f} | Net: P_corr={corr_net/100:.3f} P>=3s={np.mean(np.array(dcs_net)>=9):.3f} MC={np.median(dcs_net):6.1f} vs Asim={np.median(as_net):6.1f}")

    # 13. Window-cutoff (t_end=0.40, 0.45, 0.50 s) & bounce-time offset (dt0=-10..+10 ms) robustness of 2015-vs-3D counts
    print("\n=== [12] Window-cutoff & bounce-time offset robustness of 2015-vs-3D counts ===")
    walk40 = [m for m in walk if m.mass_msun == 40.0]
    cutoff_rob = {}
    for te in (0.40, 0.45, 0.50):
        cutoff_rob[f"{te:.2f}s"] = {}
        for ord_name in ("NMO", "IMO"):
            F_ls_t = [extract_features(m, ord_name, t_end=te) for m in oc_ls]
            F_hs_t = [extract_features(m, ord_name, t_end=te) for m in oc_hs]
            f13_t = extract_features(oc40_ls_m, ord_name, t_end=te)
            f15_t = extract_features(oc15, ord_name, t_end=te)
            fw_t = [extract_features(m, ord_name, t_end=te) for m in walk40]
            p15, pboth = [], []
            for fn in f13_t:
                de = abs(float(np.median([a[fn] - b[fn] for a, b in zip(F_ls_t, F_hs_t)])))
                d13 = abs(f13_t[fn] - f15_t[fn])
                d15 = max(abs(f15_t[fn] - x[fn]) for x in fw_t)
                if de / max(d15, 1e-30) >= 2.0:
                    p15.append(fn)
                if de / max(max(d13, d15), 1e-30) >= 2.0:
                    pboth.append(fn)
            cutoff_rob[f"{te:.2f}s"][ord_name] = {"n_pass_15v3D": len(p15), "features_15v3D": p15, "n_pass_both": len(pboth)}
            print(f"  t_end={te:.2f}s {ord_name}: 15v3D={len(p15)}/21 {p15}, both={len(pboth)}/21")

    def shift_model_t(m, dt_s):
        return NeutrinoModel(
            name=m.name, suite=m.suite, eos=m.eos, progenitor=m.progenitor, mass_msun=m.mass_msun,
            t=m.t + dt_s, L=m.L, E=m.E, alpha=m.alpha, xi_175=m.xi_175, reaches_bh=m.reaches_bh,
            t_bh=m.t_bh, dim=m.dim, transport=m.transport, sightline=m.sightline,
        )
    t0_rob = {}
    for ord_name in ("NMO", "IMO"):
        F_ls_0 = [extract_features(m, ord_name, t_end=0.45) for m in oc_ls]
        F_hs_0 = [extract_features(m, ord_name, t_end=0.45) for m in oc_hs]
        f15_0 = extract_features(oc15, ord_name, t_end=0.45)
        t0_rob[ord_name] = {}
        for dt_ms in (-10, -5, 0, 5, 10):
            fw_s = [extract_features(shift_model_t(m, dt_ms * 1e-3), ord_name, t_end=0.45) for m in walk40]
            p15 = []
            for fn in f15_0:
                de = abs(float(np.median([a[fn] - b[fn] for a, b in zip(F_ls_0, F_hs_0)])))
                d15 = max(abs(f15_0[fn] - x[fn]) for x in fw_s)
                if de / max(d15, 1e-30) >= 2.0:
                    p15.append(fn)
            t0_rob[ord_name][f"{dt_ms:+d}ms"] = {"n_pass_15v3D": len(p15), "features_15v3D": p15}
            print(f"  dt0={dt_ms:+3d}ms {ord_name}: 15v3D={len(p15)}/21 {p15}")

    out = {
        "zha_s25_peak_t": float(s25.t[ipk]),
        "zha_s25_peak_B_s": float(s25.L["nuebar"][ipk]/1e51),
        "zha_pt_table": zha_pt,
        "survivors_ood": surv_out,
        "diff_shifts_NMO": diff_out,
        "diff_shifts_other": diff_out_ord,
        "nakazato_alpha_x": nk_ax,
        "hk_pooled_E_std_over_mean": hk_pooled_out,
        "results_json_E_std_over_mean_NMO": {"analysis_a": estd_a, "analysis_c": estd_c},
        "flavor_diagnosis_s40": flavor_diag,
        "unk_ord_template_mc": unk_ord_mc,
        "raw_24group_osc_check": raw_osc_check,
        "network_icecube_mc": net_ic_mc,
        "cutoff_and_t0_robustness": {"t_end_sweep": cutoff_rob, "dt0_sweep": t0_rob},
    }
    with open(os.path.join(OUT_DIR, "followup_results.json"), "w") as f:
        json.dump(out, f, indent=2)


if __name__ == "__main__":
    main()
