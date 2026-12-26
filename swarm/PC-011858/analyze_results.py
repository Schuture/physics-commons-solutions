#!/usr/bin/env python3
"""
Aggregate and summarize all analytical JSONs and 3D particle simulation CSVs
for PC-011858 (Reverse Ostwald ripening of vapor bubbles in 3D ABPs).
Produces submission/PC-011858/data/summary_metrics.json and prints clean tables.
"""
import csv
import json
import os
import numpy as np

DATA_DIR = "submission/PC-011858/data"


def load_bub(name):
    path = os.path.join(DATA_DIR, f"{name}.csv")
    with open(path) as f:
        rows = list(csv.DictReader(f))
    return [{k: float(v) for k, v in r.items()} for r in rows]


def summarize_run(name):
    rows = load_bub(name)
    r0, rl = rows[0], rows[-1]
    # Compute mean (rho_out1 - rho_out2) over frames where both bubbles exist (R1>1.5, R2>1.5)
    both = [r for r in rows if r["t"] > 0 and r["R1"] > 1.5 and r["R2"] > 1.5]
    dro = [r["rho_out1"] - r["rho_out2"] for r in both]
    gaps = [r["gap12"] for r in both if r["gap12"] > -0.5]
    # Linear slope of V1, V2, R1, R2 over frames where both exist (or all frames before vanishing)
    alive = [r for r in rows if r["R1"] > 1.0 and r["R2"] > 1.0]
    if len(alive) >= 2:
        ts = np.array([r["t"] for r in alive])
        v1s = np.array([r["V1"] for r in alive])
        v2s = np.array([r["V2"] for r in alive])
        sl_v1 = float(np.polyfit(ts, v1s, 1)[0])
        sl_v2 = float(np.polyfit(ts, v2s, 1)[0])
    else:
        sl_v1 = sl_v2 = float("nan")
    # Also find peak V2 and end V2
    v2_peak = max(r["V2"] for r in rows)
    t_peak = [r["t"] for r in rows if r["V2"] == v2_peak][0]
    ratio_0 = r0["V2"] / r0["V1"] if r0["V1"] > 0 else float("nan")
    ratio_end = rl["V2"] / rl["V1"] if rl["V1"] > 0 else float("inf")
    return {
        "name": name,
        "N": int(r0["N"]),
        "t_end": rl["t"],
        "V1_0": r0["V1"], "R1_0": r0["R1"],
        "V1_end": rl["V1"], "R1_end": rl["R1"],
        "V2_0": r0["V2"], "R2_0": r0["R2"],
        "V2_peak": v2_peak, "t_V2_peak": t_peak,
        "V2_end": rl["V2"], "R2_end": rl["R2"],
        "Vtot_0": r0["Vtot_bub"], "Vtot_end": rl["Vtot_bub"],
        "Voth_max": max(r["Vother"] for r in rows),
        "Voth_end": rl["Vother"],
        "ratio_0": ratio_0, "ratio_end": ratio_end,
        "slope_V1": sl_v1, "slope_V2": sl_v2,
        "n_both_pos_t": len(both),
        "n_dro_pos": sum(1 for d in dro if d > 0),
        "dro_mean": float(np.mean(dro)) if dro else float("nan"),
        "dro_se": float(np.std(dro, ddof=1) / np.sqrt(len(dro))) if len(dro) > 1 else float("nan"),
        "gap_min": float(min(gaps)) if gaps else float("nan"),
        "gap_0": r0["gap12"],
        "R2_max": max(r["R2"] for r in rows),
    }


def analyze_eos():
    path = os.path.join(DATA_DIR, "eos_wca_harm_full.csv")
    with open(path) as f:
        rows = list(csv.DictReader(f))
    out = {}
    for mode in ["wca", "harmonic"]:
        sub = [r for r in rows if r["mode"] == mode]
        # Fluid branch only: exclude WCA frozen FCC points where Ubar < 0.01
        fluid = [r for r in sub if float(r["Ubar_mean"]) > 0.01]
        arr = []
        for r in fluid:
            rho = float(r["rho"])
            pc = float(r["pC_mean"])
            ub = float(r["Ubar_mean"])
            arr.append({"rho": rho, "phi": rho * np.pi / 6.0, "pC": pc, "Ubar": ub,
                        "pC_Ubar": pc * ub, "P_tot": float(r["P_tot_mean"])})
        # Check discrete Q_i = Ubar * (dpC/drho) / (pC - pC(rho_0)) across fluid points
        p0 = arr[0]["pC"]
        Q_list = []
        for i in range(1, len(arr) - 1):
            dpc = (arr[i + 1]["pC"] - arr[i - 1]["pC"]) / (arr[i + 1]["rho"] - arr[i - 1]["rho"])
            Q_list.append({"rho": arr[i]["rho"], "phi": arr[i]["phi"], "Q": arr[i]["Ubar"] * dpc / (arr[i]["pC"] - p0)})
        out[mode] = {"fluid": arr, "Q_discrete": Q_list,
                     "n_all": len(sub), "n_fluid": len(fluid)}
    return out


def main():
    runs = [
        # Purely repulsive 3D ABP controls (zero QS, zero variance coupling)
        "E_wca_pure_s101", "E_wca_pure_s202", "E_wca_pure_dt1_s101",
        "E_wca_therm_s101", "E_harm_pure_s101",
        # Hard-core 3D WCA + QS vs variance-QS (38x24x24)
        "C_wca_qs0_s101", "C_wca_cg30_s101", "C_wca_cg60_s101",
        # 3D tQSAP-ABP b0=0 controls (44x22x22 & 48x24x24)
        "B_qs_b00_s101", "D_qs_b00_R585_s101", "R_qs_b00_R685_s101",
        # 3D tQSAP-ABP + variance-QS sweep & stabilization (44x22x22, 46x22x22, 48x24x24)
        "B_qs_b10_s101", "B_qs_b15_s101", "B_qs_var15_s101",
        "B_qs_b15_R57_s101", "B_qs_var25_R57_s101",
        "D_qs_b15_R585_s101",
        "R_qs_b15_R685_s101", "R_qs_b15_R685_s202", "R_qs_b15_R685_s303",
        "R_qs_var20_R685_s101",
        # Convergence checks (dt/2, sense_dx=0.5, 56x28x28)
        "R_qs_b15_R685_dt05", "R_qs_b15_R685_sdx05", "R_qs_b15_BIG_56",
    ]
    summaries = []
    for name in runs:
        p = os.path.join(DATA_DIR, f"{name}.csv")
        if os.path.exists(p):
            summaries.append(summarize_run(name))

    print(f"{'Run':22s} {'N':>6s} {'t':>4s} {'V1: 0->end':>12s} {'V2: 0->end (pk)':>18s} {'V2/V1':>11s} {'dV1/dt':>7s} {'dV2/dt':>7s} {'dro(n+/n)':>15s} {'gap_min':>7s} {'Voth_e':>6s}")
    print("-" * 126)
    for s in summaries:
        v1s = f"{int(s['V1_0'])}->{int(s['V1_end'])}"
        v2s = f"{int(s['V2_0'])}->{int(s['V2_end'])}({int(s['V2_peak'])})"
        rat = f"{s['ratio_0']:.2f}->{s['ratio_end']:.2f}" if np.isfinite(s["ratio_end"]) else f"{s['ratio_0']:.2f}->inf"
        dro = f"{s['dro_mean']:+.3f}({s['n_dro_pos']}/{s['n_both_pos_t']})" if s["n_both_pos_t"] > 0 else "n/a"
        print(f"{s['name']:22s} {s['N']:6d} {s['t_end']:4.0f} {v1s:>12s} {v2s:>18s} {rat:>11s} {s['slope_V1']:+7.2f} {s['slope_V2']:+7.2f} {dro:>15s} {s['gap_min']:7.2f} {int(s['Voth_end']):6d}")

    eos = analyze_eos()
    print("\n=== DISCRETE Q(rho) ON MEASURED 3D FLUID EOS (Dr=0.05) ===")
    for mode in ["wca", "harmonic"]:
        print(f"  {mode} (fluid {eos[mode]['n_fluid']}/{eos[mode]['n_all']} pts):")
        for q in eos[mode]["Q_discrete"]:
            print(f"    rho={q['rho']:.3f} (phi={q['phi']:.3f}): Q={q['Q']:.5f}")

    # Load theory JSONs for completeness check
    with open("submission/PC-011858/theory_summary.json") as f:
        tsum = json.load(f)
    with open("submission/PC-011858/ostwald_b0_scan.json") as f:
        bsum = json.load(f)

    # Aggregate 3-seed R_qs_b15_R685 statistics
    r3 = [s for s in summaries if s["name"] in ("R_qs_b15_R685_s101", "R_qs_b15_R685_s202", "R_qs_b15_R685_s303")]
    agg = {}
    if len(r3) == 3:
        agg["R_qs_b15_3seed"] = {
            "dV1_pct_mean": float(np.mean([(s["V1_end"] - s["V1_0"]) / s["V1_0"] * 100 for s in r3])),
            "dV1_pct_se": float(np.std([(s["V1_end"] - s["V1_0"]) / s["V1_0"] * 100 for s in r3], ddof=1) / np.sqrt(3)),
            "dV2_from_pk_pct_mean": float(np.mean([(s["V2_end"] - s["V2_peak"]) / s["V2_peak"] * 100 for s in r3])),
            "ratio_0_mean": float(np.mean([s["ratio_0"] for s in r3])),
            "ratio_end_mean": float(np.mean([s["ratio_end"] for s in r3])),
            "ratio_end_se": float(np.std([s["ratio_end"] for s in r3], ddof=1) / np.sqrt(3)),
            "dro_mean": float(np.mean([s["dro_mean"] for s in r3])),
            "dro_se": float(np.std([s["dro_mean"] for s in r3], ddof=1) / np.sqrt(3)),
            "n_dro_pos_tot": sum(s["n_dro_pos"] for s in r3),
            "n_dro_tot": sum(s["n_both_pos_t"] for s in r3),
        }
        print("\n=== 3-SEED AGGREGATE (R_qs_b15_R685 s101/s202/s303) ===")
        print(json.dumps(agg["R_qs_b15_3seed"], indent=2))

    # Multi-threshold robustness on R_qs_b15_R685_s101/s202/s303 & R_qs_b00_R685_s101 profiles
    prof_checks = {}
    for name, thrs in [
        ("R_qs_b00_R685_s101", [1.5, 1.7, 1.9]),
        ("R_qs_b15_R685_s101", [2.0, 2.2, 2.5]),
        ("R_qs_b15_R685_s202", [2.0, 2.2, 2.5]),
        ("R_qs_b15_R685_s303", [2.0, 2.2, 2.5]),
    ]:
        pp = os.path.join(DATA_DIR, f"{name}_prof.csv")
        if not os.path.exists(pp):
            continue
        with open(pp) as f:
            prows = list(csv.DictReader(f))
        ts = sorted(set(float(r["t"]) for r in prows))
        dros = []
        for t in ts:
            out_pair = {}
            for bid in (1, 2):
                sub = [r for r in prows if float(r["t"]) == t and int(r["id"]) == bid]
                if not sub:
                    continue
                rb = float(sub[0]["R_bub"])
                shell = [float(r["rho"]) for r in sub if rb + 1.5 <= float(r["r"]) <= rb + 3.2]
                if shell:
                    out_pair[bid] = float(np.mean(shell))
            if 1 in out_pair and 2 in out_pair:
                dros.append(out_pair[1] - out_pair[2])
        prof_checks[name] = {
            "n_t": len(dros),
            "dro_prof_mean": float(np.mean(dros)) if dros else float("nan"),
            "dro_prof_se": float(np.std(dros, ddof=1) / np.sqrt(len(dros))) if len(dros) > 1 else float("nan"),
            "n_pos": sum(1 for d in dros if d > 0),
        }

    out = {
        "runs": summaries,
        "aggregates": agg,
        "profile_dro_checks": prof_checks,
        "eos": eos,
        "lo_asymptotics_count": len(tsum["asymptotics"]),
        "b0_scan_ok_count": sum(1 for r in bsum["b0_scan_dd"] if r.get("ok")),
    }
    with open(os.path.join(DATA_DIR, "summary_metrics.json"), "w") as f:
        json.dump(out, f, indent=2)
    print("\nSaved submission/PC-011858/data/summary_metrics.json")


if __name__ == "__main__":
    main()
