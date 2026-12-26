#!/usr/bin/env python3
"""Validate 13 nuclear mass models for Q_EC against AME2026 measured values in Z=101-118
and quantify the Q_EC-model-driven EC/beta+ rate uncertainty on candidate SHN."""
import csv
import math
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
RES = HERE / "results"
RES.mkdir(parents=True, exist_ok=True)

MODELS = ["FRDM12", "WS4", "WS4_RBF", "UNEDF1", "UNEDF2", "SLY4", "SKMS", "SKP", "SV", "D1M", "HFB24", "BCPM", "DRHBc_PCPK1"]
EL_MAP = {101: "Md", 102: "No", 103: "Lr", 104: "Rf", 105: "Db", 106: "Sg",
          107: "Bh", 108: "Hs", 109: "Mt", 110: "Ds", 111: "Rg", 112: "Cn",
          113: "Nh", 114: "Fl", 115: "Mc", 116: "Lv", 117: "Ts", 118: "Og"}


def ec_ps(Q, b_row):
    if Q <= 0:
        return 0.0
    # Approximate dominant subshell weights (from Og294 LO FF 1-)
    ws = [("B_1s_keV", 0.653), ("B_2s_keV", 0.187), ("B_2p1_keV", 0.054),
          ("B_3s_keV", 0.057), ("B_3p1_keV", 0.019), (None, 0.030)]
    s = 0.0
    for key, w in ws:
        B = (float(b_row[key]) / 1000.0) if key is not None else 0.004
        s += w * max(Q - B, 0.0) ** 2
    return s


def main():
    qrows = {r["nucl"]: r for r in csv.DictReader(open(DATA / "qec_multimodel_z101_118.csv"))}
    arows = list(csv.DictReader(open(DATA / "ame_nubase_z101_118.csv")))
    brows = {int(r["Z"]): r for r in csv.DictReader(open(RES / "bound_ec_by_Z.csv"))}
    crows = list(csv.DictReader(open(RES / "candidates_full.csv")))

    # 1. Validate each model against AME2026 measured (non-'#') Q_EC in Z=101-118
    val_rows = []
    for m in MODELS:
        diffs = []
        diffs_104 = []
        for r in arows:
            if r["iso"] == "0" and r["QEC_26_est"] == "False" and r["QEC_26_MeV"]:
                Z = int(r["Z"]); A = int(r["A"])
                nucl = f"{EL_MAP[Z]}{A}"
                if nucl in qrows and qrows[nucl][f"Q_{m}"]:
                    d = float(qrows[nucl][f"Q_{m}"]) - float(r["QEC_26_MeV"])
                    diffs.append(d)
                    if Z >= 104:
                        diffs_104.append(d)
        arr = np.array(diffs)
        a104 = np.array(diffs_104)
        val_rows.append({
            "model": m, "n_meas_Z101_118": len(arr),
            "bias_MeV": float(np.mean(arr)), "rmse_MeV": float(np.sqrt(np.mean(arr ** 2))),
            "max_abs_MeV": float(np.max(np.abs(arr))),
            "n_meas_Z104_118": len(a104),
            "rmse_Z104_MeV": float(np.sqrt(np.mean(a104 ** 2))) if len(a104) else None,
        })
    val_rows.sort(key=lambda x: x["rmse_MeV"])
    with open(RES / "qec_model_validation.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(val_rows[0].keys()))
        w.writeheader(); w.writerows(val_rows)

    print("=== 13-model Q_EC validation vs AME2026 measured (Z=101-118) ===")
    for v in val_rows:
        print(f"  {v['model']:13s}: n={v['n_meas_Z101_118']:2d}  bias={v['bias_MeV']:+.3f} MeV  RMSE={v['rmse_MeV']:.3f} MeV  (Z>=104 n={v['n_meas_Z104_118']}: {v['rmse_Z104_MeV']:.3f})")

    # 2. Candidate Z>=104 Q_EC spread and implied EC-rate factor min/max across 13 models
    #    (plus subset of top-performing RMSE < 0.5 MeV models: FRDM12, HFB24, SV, SKP, WS4, WS4_RBF, BCPM, D1M!)
    top_models = [v["model"] for v in val_rows if v["rmse_MeV"] < 0.50]
    sens_rows = []
    for c in crows:
        if int(c["Z"]) < 104:
            continue
        nucl = c["nucl"]
        if nucl not in qrows:
            continue
        Z = int(c["Z"]); b_row = brows[Z]
        q_ame = float(c["QEC_26_MeV"]) if c["QEC_26_MeV"] else None
        q_est = c["QEC_26_est"]
        qr = qrows[nucl]
        vals_all = [float(qr[f"Q_{m}"]) for m in MODELS if qr[f"Q_{m}"]]
        vals_top = [float(qr[f"Q_{m}"]) for m in top_models if qr[f"Q_{m}"]]
        if not vals_all or q_ame is None or q_ame <= 0:
            continue
        ps_ame = max(ec_ps(q_ame, b_row), 1e-12)
        ps_all = [ec_ps(q, b_row) / ps_ame for q in vals_all]
        ps_top = [ec_ps(q, b_row) / ps_ame for q in vals_top]
        B1s = float(b_row["B_1s_keV"]) / 1000.0
        sens_rows.append({
            "nucl": nucl, "Z": Z, "A": int(c["A"]), "QEC_26": q_ame, "QEC_26_est": q_est,
            "n_all": len(vals_all), "Q_all_mean": float(np.mean(vals_all)), "Q_all_std": float(np.std(vals_all, ddof=1)),
            "Q_all_min": min(vals_all), "Q_all_max": max(vals_all),
            "n_K_forbid_all": sum(1 for q in vals_all if q < B1s),
            "n_Qneg_all": sum(1 for q in vals_all if q <= 0.0),
            "ec_fac_all_min": min(ps_all), "ec_fac_all_max": max(ps_all),
            "n_top8": len(vals_top), "Q_top8_std": float(np.std(vals_top, ddof=1)),
            "ec_fac_top8_min": min(ps_top), "ec_fac_top8_max": max(ps_top),
        })
    with open(RES / "qec_candidate_sensitivity.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(sens_rows[0].keys()))
        w.writeheader(); w.writerows(sens_rows)

    print(f"\n=== Key unmeasured/candidate Q_EC spread (top8 RMSE<0.50: {top_models}) ===")
    for s in sens_rows:
        if s["nucl"] in ("Rf255", "Rf257", "Rf259", "Rf263", "Db256", "Db258", "Db262", "Db266", "Db268", "Sg259", "Sg267", "Bh262", "Bh266", "Hs269", "Fl290", "Mc290"):
            print(f"  {s['nucl']:6s} Q26={s['QEC_26']:.3f} (est={s['QEC_26_est']:5s}) | "
                  f"all13=[{s['Q_all_min']:.2f},{s['Q_all_max']:.2f}] (std={s['Q_all_std']:.2f}) -> EC [{s['ec_fac_all_min']:.2f},{s['ec_fac_all_max']:.2f}]x | "
                  f"top8 std={s['Q_top8_std']:.2f} -> [{s['ec_fac_top8_min']:.2f},{s['ec_fac_top8_max']:.2f}]x | K_forbid={s['n_K_forbid_all']}")


if __name__ == "__main__":
    main()
