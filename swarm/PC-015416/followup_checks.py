"""Targeted follow-up verification checks for PC-015416:
1. Verify Zha_2021 s25 PT spike is physical (smooth multi-ms burst vs NaN/glitch).
2. Test the 3 systematic-floor-surviving single features (dlnE_dlnR_IBD [Unosc],
   E_std_over_mean [NMO], w_burst_DUNE [IMO]) on ALL OOD models individually.
3. Check differential sign consistency of (soft - stiff) across OC13 (LS220-HShen),
   Nakazato (LS220-Shen, LS220-Togashi on common [0.01, 0.34] s!), and SK15 (LS220-SFHo).
4. Verify Network Asimov scaling analytically (HK d^-2 vs IceCube d^-4).
5. Check SK 22.5 kt (fiducial) vs 32 kt (Table 1 benchmark) d_max scaling.
"""
from __future__ import annotations
import json
import os
import numpy as np
from loaders import (
    load_oconnor2013, load_oconnor2015, load_nakazato2013_bh,
    load_zha2021, load_warren2020_failed, load_sukhbold2015,
    load_walk2019, load_fornax2024,
)
from analyze_degeneracy import extract_features
from detectors import compute_differential_rate, apply_energy_resolution, DETECTORS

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

    # 2. Single-feature OOD test for the 3 survivors of Analysis C
    print("\n=== [2] Single-feature OOD test for the 3 Analysis-C survivors ===")
    survivors = [
        ("Unosc", "dlnE_dlnR_IBD"),
        ("NMO", "E_std_over_mean"),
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
    d_3d_hk = max(abs(v_oc40 - vw) for vw in v_walk)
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
        "med_dEOS": round(d_eos_hk, 5),
        "OC13_s40_LS220": round(v_oc40, 5),
        "OC15_s40_LS220": round(v_oc15, 5),
        "Walk19_s40_LS220": [round(x, 5) for x in v_walk],
        "NK_Togashi": round(v_nktg, 5),
        "NK_Shen": round(v_nksh, 5),
        "d_GR1D": round(d_gr1d_hk, 5),
        "d_3D": round(d_3d_hk, 5),
        "snr_vs_GR1D": round(abs(d_eos_hk) / max(d_gr1d_hk, 1e-30), 2),
        "snr_vs_3D": round(abs(d_eos_hk) / max(d_3d_hk, 1e-30), 2),
        "mc_s20_LS220": mc_hk,
    }
    print(f"  |dEOS|={abs(d_eos_hk):.5f}, dGR1D={d_gr1d_hk:.5f} ({hk_pooled_out['snr_vs_GR1D']:.2f}x), d3D={d_3d_hk:.5f} ({hk_pooled_out['snr_vs_3D']:.2f}x), NK_Tg={v_nktg:.5f} vs NK_Sh={v_nksh:.5f}")
    print(f"  MC s20 LS220: 10kpc std={mc_hk['10kpc']['std']:.5f} ({mc_hk['10kpc']['sigma_sep']:.2f}s), 5kpc std={mc_hk['5kpc']['std']:.5f} ({mc_hk['5kpc']['sigma_sep']:.2f}s)")

    # Print LOPO / AUC / overlap stats for E_std_over_mean [NMO] directly from results.json
    estd_a = [x for x in r["analysis_a"]["NMO"]["single"] if x["feature"] == "E_std_over_mean"][0]
    estd_c = [x for x in r["analysis_c"]["NMO"] if x["feature"] == "E_std_over_mean"][0]
    print(f"  results.json E_std_over_mean [NMO]: D_M={estd_a['mahalanobis']:.3f}, acc={estd_a['lopo_acc']:.3f}, auc={estd_a['lopo_auc']:.3f}, ov={estd_a['overlap_1d']:.3f}, SNR_GR1D={estd_c['snr_vs_GR1D']:.2f}x, SNR_3D={estd_c['snr_vs_3D']:.2f}x")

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
    }
    with open(os.path.join(OUT_DIR, "followup_results.json"), "w") as f:
        json.dump(out, f, indent=2)


if __name__ == "__main__":
    main()
