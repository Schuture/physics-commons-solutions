"""Generate summary tables and sensitivity diagnostics for PC-011570."""
from __future__ import annotations

import csv
import json
import os
import sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import decomp_methods as dm


def write_spectra(ddir, files):
    """Export the six main archived spectra, without rebinning or interpolation."""
    columns = ["dim", "N", "Tp", "n_cfg", "sigma_w", "omega", "D"]
    cuts = (2, 3, 5, 8)
    for k in cuts:
        columns.extend([f"D_Q_k{k}", f"D_rest_k{k}"])
    columns.extend(["D_ph_el_Debye", "D_ph_SQ_cont", "D_ph_SQ_disc", "D_PR_010"])
    with open(os.path.join(ddir, "glass_spectra.csv"), "w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(columns)
        for fn in files:
            if "_N1000_" not in fn:
                continue
            with open(os.path.join(ddir, fn)) as f:
                data = json.load(f)
            tp = fn.split("_Tp")[1].removesuffix(".json")
            s = data["spectra"]
            for j, w in enumerate(s["grid"]):
                total = s["D_tot"][j]
                row = [data["dim"], data["N"], tp, data["n_cfg"], data["sigma_w"], w, total]
                for k in cuts:
                    val = s[f"D_Q_A_d_{k}"][j]
                    row.extend([val, total - val])
                row.extend(s[name][j] for name in ("D_ph_deb_el", "D_ph_nl_odd",
                                                   "D_ph_nl_disc", "D_Q_pr_010"))
                writer.writerow(row)


def main():
    base = os.path.dirname(os.path.abspath(__file__))
    ddir = os.path.join(base, "data")

    def ld(name):
        p = os.path.join(ddir, name)
        return json.load(open(p)) if os.path.exists(p) else None

    out = {}

    # The per-configuration files are unavailable. The posted gtol_check
    # supplies the paired g12 subset statistics. Do not substitute the
    # unpaired 18-configuration main ensemble.
    d_ref = ld("paired_g12_summary.json")
    d10 = ld("glass_2d_N1000_Tp0.70_g10.json")
    if d_ref and d10:
        assert d_ref["n_cfg"] == d10["n_cfg"] == 10
        paired = True
        lbl = "PAIRED 10-vs-10, archived summary"
        print(f"=== GTOL CHECK ({lbl}, @1e-12 vs @1e-10, 2D N=1000 Tp=0.70) ===")
        gtol = {"paired": paired, "n_12": d_ref["n_cfg"], "n_10": d10["n_cfg"],
                "e_IS_12": d_ref["mean_e_IS"], "e_IS_10": d10["mean_e_IS"],
                "max_grms_12": d_ref["max_grms"], "max_grms_10": d10["max_grms"]}
        print(f"  e_IS: 1e-12={d_ref['mean_e_IS']:.6f} (gmax={d_ref['max_grms']:.2e}) | 1e-10={d10['mean_e_IS']:.6f} (gmax={d10['max_grms']:.2e})")
        for k in ["A_d_2", "A_d_3", "A_d_5", "A_d_8", "cr_nl", "sq_mf", "sq_adapt", "sq_trough", "pr_010"]:
            if k not in d_ref["integrals"] or k not in d10["integrals"]:
                continue
            v12, s12 = d_ref["integrals"][k], d_ref["integrals_sem"][k]
            v10, s10 = d10["integrals"][k], d10["integrals_sem"][k]
            diff = v10 - v12
            gtol[k] = {"g12": v12, "g12_sem": s12, "g10": v10, "g10_sem": s10, "diff_pct": 100.0 * diff / max(v12, 1e-12)}
            print(f"  {k:10s}: 1e-12={v12:.4f}+/-{s12:.4f} | 1e-10={v10:.4f}+/-{s10:.4f} | rel={gtol[k]['diff_pct']:+.2f}%")
        out["gtol_check"] = gtol

    # 2. Exact clean odd_cubic refit of 2D N=8000 on un-truncated q <= 0.25
    print("\n=== CLEAN 2D N=8000 DISPERSION REFIT (q <= 0.25, below w_max ceiling) ===")
    refit8k = {}
    for tp in ("0.70", "0.40"):
        d8 = ld(f"glass_2d_N8000_Tp{tp}.json")
        if d8 is None:
            continue
        qs = np.array(d8["disp"]["q_sq"], dtype=float)
        ws = np.array(d8["disp"]["w_s_sq"], dtype=float)
        sem = np.array(d8["disp"]["w_s_sq_sem"], dtype=float)
        ok = np.isfinite(ws) & (qs <= 0.25)
        fit_o = dm.fit_dispersion(qs[ok], ws[ok], sem[ok], q_fit_max=0.25, model="odd_cubic")
        fit_lin = dm.fit_dispersion(qs[ok], ws[ok], sem[ok], q_fit_max=0.25, model="linear")
        qi = np.array(d8["disp"]["q"], dtype=float)
        wi = np.array(d8["disp"]["w_s_iw"], dtype=float)
        j = int(np.argmin(np.abs(qi - 0.2266)))
        js = int(np.argmin(np.abs(qs - 0.2266)))
        refit8k[tp] = {
            "cs_el": d8["elastic"]["cs_el_mean"],
            "c_s_lin": fit_lin["c"], "c_s_lin_err": fit_lin["c_err"],
            "c_s_odd": fit_o["c"], "c_s_odd_err": fit_o["c_err"],
            "b_odd": fit_o["params"][1], "rmse": fit_o["rmse"], "n_pts": fit_o["n_pts"],
            "ws_iw_over_q_0227": float(wi[j] / qi[j]),
            "ws_sq_over_q_0227": float(ws[js] / qs[js]),
            "xi_s_iw_bvk": d8["disp"]["fit_s_iw_bvk"]["xi"],
        }
        print(f"  Tp={tp}: cs_el={refit8k[tp]['cs_el']:.3f} | SQ_lin={fit_lin['c']:.3f}+/-{fit_lin['c_err']:.3f} | "
              f"SQ_odd c_s={fit_o['c']:.3f}+/-{fit_o['c_err']:.3f} b={fit_o['params'][1]:+.2f} rmse={fit_o['rmse']:.4f} (n={fit_o['n_pts']}) | "
              f"q=0.227: IW/q={wi[j]/qi[j]:.3f}, SQ/q={ws[js]/qs[js]:.3f} | xi_s_IW={refit8k[tp]['xi_s_iw_bvk']:.2f}")
    out["refit_2d_8k"] = refit8k

    # 3. Full glass ensemble summary table (elastic, dispersion, integrals, sensitivity)
    glass_files = [
        "glass_2d_N1000_Tp0.70.json", "glass_2d_N1000_Tp0.40.json", "glass_2d_N1000_Tp0.12.json",
        "glass_2d_N4000_Tp0.70.json", "glass_2d_N4000_Tp0.40.json",
        "glass_2d_N8000_Tp0.70.json", "glass_2d_N8000_Tp0.40.json",
        "glass_3d_N1000_Tp0.70.json", "glass_3d_N1000_Tp0.45.json", "glass_3d_N1000_Tp0.18.json",
        "glass_3d_N2000_Tp0.70.json", "glass_3d_N4000_Tp0.70.json",
    ]
    print("\n=== FULL ENSEMBLE SUMMARY ===")
    # For historical files the model flag was missing. Use the original
    # submission's explicit run list rather than calling every file legacy.
    odd_files = {"glass_2d_N1000_Tp0.70.json", "glass_2d_N4000_Tp0.70.json",
                 "glass_2d_N8000_Tp0.70.json", "glass_2d_N8000_Tp0.40.json"}
    ens = {}
    for fn in glass_files:
        d = ld(fn)
        if d is None:
            continue
        disp = d["disp"]
        recorded_weight_model = d.get("disp_model_for_weights")
        model = recorded_weight_model or ("odd_cubic" if fn in odd_files else "legacy_bvk")
        if "integrals" not in d:
            model = None
        entry = {
            "dim": d["dim"], "N": d["N"], "n_cfg": d["n_cfg"],
            "mean_z": d["mean_z"], "mean_e_IS": d["mean_e_IS"], "mean_P": d["mean_P"],
            "max_grms": d["max_grms"], "n_neg_total": d["n_neg_total"],
            "n_shear_unstable": d.get("n_shear_unstable"),
            "cs_el": d["elastic"]["cs_el_mean"],
            "cl_el_raw": d["elastic"]["cl_el_raw_mean"],
            "iw_s_c": disp["fit_s_iw_bvk"]["c"], "iw_s_xi": disp["fit_s_iw_bvk"]["xi"],
            "iw_l_c": disp["fit_l_iw_bvk"]["c"], "iw_l_xi": disp["fit_l_iw_bvk"]["xi"],
            "sq_s_odd_c": disp.get("fit_s_odd", {}).get("c"),
            "sq_s_odd_b": (disp.get("fit_s_odd", {}).get("params", [0, 0])[1] if len(disp.get("fit_s_odd", {}).get("params", [])) > 1 else 0.0),
            "sq_s_odd_rmse": disp.get("fit_s_odd", {}).get("rmse"),
            "A_lam_ph_mean": d.get("A_lam_ph_mean"),
            "A_n_top_used": d.get("A_n_top_used"),
            "A_min_lam_returned": d.get("A_min_lam_returned"),
            "A_min_lam_over_lam_ph": d.get("A_min_lam_over_lam_ph"),
            "phm_rank_mean": d.get("phm_rank_mean"),
            "disp_model_for_weights": model,
            "weight_model_source": (("file" if recorded_weight_model else "original solution, section 4.2")
                                    if model is not None else None),
        }
        if not disp["q_sq"]:
            # A CG-only record copies the IW fit into the SQ slots.
            entry["sq_s_odd_c"] = entry["sq_s_odd_b"] = entry["sq_s_odd_rmse"] = None
        if "integrals" in d:
            entry["w_win"] = [d["w_lo"], d["spectra"]["w_hi_use"]]
            entry["integrals"] = d["integrals"]
            entry["integrals_sem"] = d["integrals_sem"]
            entry["slice_corr"] = d.get("slice_corr", {})
        ens[fn] = entry
        sq_note = (f"SQ_s(c={entry['sq_s_odd_c']:.3f},b={entry['sq_s_odd_b']:+.3f})"
                   if disp["q_sq"] else "no SQ spectra")
        print(f"  {fn:30s} n={d['n_cfg']:2d} z={d['mean_z']:5.2f} e={d['mean_e_IS']:.4f} cs_el={entry['cs_el']:.3f} "
              f"IW_s(c={entry['iw_s_c']:.3f},xi={entry['iw_s_xi']:.2f}) {sq_note} "
              f"neg={d['n_neg_total']} gmax={d['max_grms']:.1e}")
    out["ensembles"] = ens
    write_spectra(ddir, glass_files)

    # 4. Cutoff / threshold sensitivity at N=1000 (2D Tp=0.70, 0.12; 3D Tp=0.70, 0.18)
    print("\n=== THRESHOLD SENSITIVITY (N=1000) ===")
    for fn in ["glass_2d_N1000_Tp0.70.json", "glass_2d_N1000_Tp0.12.json", "glass_3d_N1000_Tp0.70.json", "glass_3d_N1000_Tp0.18.json"]:
        d = ld(fn)
        if not d:
            continue
        ig = d["integrals"]
        print(f"  {fn}:")
        print(f"    A_d (2,3,5,8): {ig['A_d_2']:.4f}, {ig['A_d_3']:.4f}, {ig['A_d_5']:.4f}, {ig['A_d_8']:.4f}  (2/8={ig['A_d_2']/max(ig['A_d_8'],1e-12):.2f}x, 2/5={ig['A_d_2']/max(ig['A_d_5'],1e-12):.2f}x)")
        print(f"    CR  (gQ=0.85,1.0,1.25): {ig['cr_nl_085']:.4f}, {ig['cr_nl']:.4f}, {ig['cr_nl_125']:.4f}")
        print(f"    SQ  (eta=1.5,2.0,2.5,3.0): {ig['sq_eta15']:.4f}, {ig['sq_adapt']:.4f}, {ig['sq_eta25']:.4f}, {ig['sq_eta30']:.4f}")
        print(f"    PR  (0.02,0.05,0.10,0.20): {ig['pr_002']:.4f}, {ig['pr_005']:.4f}, {ig['pr_010']:.4f}, {ig['pr_020']:.4f}")

    # 5. Fixed-omega slice correlations across all N=1000 real glasses
    print("\n=== FIXED-OMEGA SLICE CORRELATIONS (N=1000) ===")
    for fn in ["glass_2d_N1000_Tp0.70.json", "glass_2d_N1000_Tp0.40.json", "glass_2d_N1000_Tp0.12.json",
               "glass_3d_N1000_Tp0.70.json", "glass_3d_N1000_Tp0.45.json", "glass_3d_N1000_Tp0.18.json"]:
        d = ld(fn)
        if not d or "slice_corr" not in d:
            continue
        print(f"  {fn}:")
        for sl, v in d["slice_corr"].items():
            print(f"    [{sl}] n={v['n_modes']:4d}: r(Ad2,CR)={v.get('A_d_2_vs_cr', np.nan):+.3f} "
                  f"r(Ad2,Av2)={v.get('A_d_2_vs_A_v_2', np.nan):+.3f} "
                  f"r(Ad2,SQ)={v.get('A_d_2_vs_sq_ad', np.nan):+.3f} "
                  f"r(Ad2,-PR)={v.get('A_d_2_vs_negPR', np.nan):+.3f} "
                  f"r(Ad2,PHM)={v.get('A_d_2_vs_phm', np.nan):+.3f}")

    # 6. Residual of the two separately accumulated KDEs in the synthetic runs
    sb = ld("synthetic_benchmark.json")
    print("\n=== CONSERVATION CHECK ===")
    print(f"  synthetic max_conservation_err = {max(c['max_conservation_err'] for c in sb['cases']):.2e}")

    out_path = os.path.join(ddir, "summary_tables.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2, allow_nan=False)
        f.write("\n")
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
