"""Compile and run PC-002282 2D axisymmetric HLLC hydro benchmarks, revised 51-run
nucleus grid (5 jet-off controls + 46 jet runs across v_j = 25, 50, 100 with both
same-solid-angle theta > theta_j and full 0-90 deg diagnostics), and resolution
convergence (3-level on L300_t30_hr25 + 2-level on choked light-jet v50_Pi69p7_t30_hr25).
Strictly <= 2 CPU cores via OMP_NUM_THREADS=2.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
import shutil
import subprocess
import time
import numpy as np
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
TMP = os.environ.get("TMPDIR") or os.path.join(HERE, "_tmp")
BIN = os.path.join(TMP, "jet2d_hllc")
os.makedirs(TMP, exist_ok=True)


def exact_sod(x: np.ndarray, t: float = 0.2, x0: float = 0.5, gam: float = 1.4) -> np.ndarray:
    rl, ul, pl = 1.0, 0.0, 1.0
    rr, ur, pr = 0.125, 0.0, 0.1
    cl, cr = math.sqrt(gam * pl / rl), math.sqrt(gam * pr / rr)

    def f(p, pk, rk, ck):
        if p > pk:
            return (p - pk) * math.sqrt(2.0 / ((gam + 1.0) * rk) / (p + (gam - 1.0) / (gam + 1.0) * pk))
        return 2.0 * ck / (gam - 1.0) * ((p / pk) ** ((gam - 1.0) / (2.0 * gam)) - 1.0)

    pm = brentq(lambda p: f(p, pl, rl, cl) + f(p, pr, rr, cr) + (ur - ul), 1e-6, 2.0)
    um = 0.5 * (ul + ur) + 0.5 * (f(pm, pr, rr, cr) - f(pm, pl, rl, cl))
    r_sl = rl * (pm / pl) ** (1.0 / gam)
    c_sl = cl * (pm / pl) ** ((gam - 1.0) / (2.0 * gam))
    r_sr = rr * ((pm / pr + (gam - 1.0) / (gam + 1.0)) / ((gam - 1.0) / (gam + 1.0) * pm / pr + 1.0))
    s_hl, s_tl = ul - cl, um - c_sl
    s_r = ur + cr * math.sqrt((gam + 1.0) / (2.0 * gam) * pm / pr + (gam - 1.0) / (2.0 * gam))
    out = np.zeros((len(x), 3))
    for i, xi in enumerate(x):
        s = (xi - x0) / t
        if s < s_hl:
            out[i] = [rl, ul, pl]
        elif s < s_tl:
            u = 2.0 / (gam + 1.0) * (cl + 0.5 * (gam - 1.0) * ul + s)
            c = 2.0 / (gam + 1.0) * (cl + 0.5 * (gam - 1.0) * (ul - s))
            out[i] = [rl * (c / cl) ** (2.0 / (gam - 1.0)), u, pl * (c / cl) ** (2.0 * gam / (gam - 1.0))]
        elif s < um:
            out[i] = [r_sl, um, pm]
        elif s < s_r:
            out[i] = [r_sr, um, pm]
        else:
            out[i] = [rr, ur, pr]
    return out


def run_cmd(args: list[str]) -> float:
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "2"
    t0 = time.time()
    subprocess.run(args, check=True, env=env)
    return time.time() - t0


def read_diag(path: str) -> list[dict[str, float]]:
    with open(path) as f:
        return [{k: float(v) for k, v in r.items()} for r in csv.DictReader(f)]


def summarize_benchmarks() -> dict:
    if not os.path.exists(os.path.join(TMP, "sod_snap.csv")):
        run_cmd([BIN, "--mode", "sod", "--nr", "400", "--nt", "1", "--r_in", "0.0", "--r_out", "1.0",
                 "--gam", "1.4", "--t_end", "0.2", "--out", os.path.join(TMP, "sod.csv"),
                 "--snap", os.path.join(TMP, "sod_snap.csv")])
    if not os.path.exists(os.path.join(TMP, "sedov.csv")):
        run_cmd([BIN, "--mode", "sedov", "--nr", "128", "--nt", "16", "--r_in", "0.0", "--r_out", "0.6",
                 "--gam", "1.4", "--t_end", "0.05", "--cfl", "0.3", "--out", os.path.join(TMP, "sedov.csv"), "--n_diag", "40"])
    if not os.path.exists(os.path.join(TMP, "bondi.csv")):
        run_cmd([BIN, "--mode", "bondi", "--nr", "128", "--nt", "8", "--r_in", "0.15", "--r_out", "4.0",
                 "--gam", "1.5", "--t_end", "4.0", "--cfl", "0.3", "--out", os.path.join(TMP, "bondi.csv"), "--n_diag", "20"])
    if not os.path.exists(os.path.join(TMP, "bubble_iso.csv")):
        run_cmd([BIN, "--mode", "bubble", "--nr", "128", "--nt", "32", "--r_in", "1.0", "--r_out", "40.0",
                 "--gam", "1.6666667", "--theta_j", "90.0", "--L_j", "50.0", "--v_j", "10.0", "--M_j", "10.0",
                 "--t_end", "12.0", "--cfl", "0.3", "--out", os.path.join(TMP, "bubble_iso.csv"), "--n_diag", "40"])
    if not os.path.exists(os.path.join(TMP, "bubble_jet.csv")):
        run_cmd([BIN, "--mode", "bubble", "--nr", "128", "--nt", "64", "--r_in", "1.0", "--r_out", "40.0",
                 "--gam", "1.3333333", "--theta_j", "15.0", "--L_j", "200.0", "--v_j", "15.0", "--M_j", "10.0",
                 "--t_end", "10.0", "--cfl", "0.3", "--out", os.path.join(TMP, "bubble_jet.csv"), "--n_diag", "40"])

    sod = read_diag(os.path.join(TMP, "sod_snap.csv"))
    xs = np.array([r["x"] for r in sod])
    ex = exact_sod(xs)
    l1 = {k: float(np.mean(np.abs(np.array([r[k] for r in sod]) - ex[:, j]))) for j, k in enumerate(["rho", "vx", "p"])}

    sed = read_diag(os.path.join(TMP, "sedov.csv"))
    ts, rs, es = np.array([r["t"] for r in sed]), np.array([r["r_shock"] for r in sed]), np.array([r["E_tot"] for r in sed])
    ms = ts >= 0.005
    sed_slope = float(np.polyfit(np.log(ts[ms]), np.log(rs[ms]), 1)[0])

    bon = read_diag(os.path.join(TMP, "bondi.csv"))
    bi = read_diag(os.path.join(TMP, "bubble_iso.csv"))
    tb, rb, eb = np.array([r["t"] for r in bi]), np.array([r["r_head"] for r in bi]), np.array([r["E_cocoon"] for r in bi])
    mb = (tb >= 2.0) & (tb <= 11.0) & (rb < 35.0)
    bi_slope = float(np.polyfit(np.log(tb[mb]), np.log(rb[mb]), 1)[0])

    bj = read_diag(os.path.join(TMP, "bubble_jet.csv"))
    tj, rj, ej = np.array([r["t"] for r in bj]), np.array([r["r_head"] for r in bj]), np.array([r["E_cocoon"] for r in bj])
    mj = (tj >= 1.5) & (tj <= 9.0) & (rj < 34.0)
    bj_slope = float(np.polyfit(np.log(tj[mj]), np.log(rj[mj]), 1)[0])

    shutil.copy2(os.path.join(TMP, "sod_snap.csv"), os.path.join(HERE, "bench_sod_snap.csv"))
    shutil.copy2(os.path.join(TMP, "bubble_iso.csv"), os.path.join(HERE, "bench_bubble_iso.csv"))
    shutil.copy2(os.path.join(TMP, "bubble_jet.csv"), os.path.join(HERE, "bench_bubble_jet.csv"))
    return {
        "sod_N400": {"L1_rho": round(l1["rho"], 5), "L1_vx": round(l1["vx"], 5), "L1_p": round(l1["p"], 5)},
        "sedov_128x16": {"E_tot_0": es[0], "E_tot_end": es[-1], "E_drift": float((es[-1] - es[0]) / es[0]),
                         "R_end": float(rs[-1]), "R_exact": round(1.033 * 0.05**0.4, 4), "slope_Rs": round(sed_slope, 4)},
        "bondi_128x8_gam15": {"Mdot_0": bon[0]["Mdot_in"], "Mdot_end": bon[-1]["Mdot_in"],
                              "Mdot_exact": bon[0]["Mdot_exact"],
                              "Mdot_rel_err": round(abs(bon[-1]["Mdot_in"] - bon[0]["Mdot_exact"]) / bon[0]["Mdot_exact"], 5),
                              "max_rel_err_rho": round(bon[-1]["max_rel_err_rho"], 5)},
        "bubble_iso_128x32": {"slope_R": round(bi_slope, 4), "exact_weaver1977": 0.6,
                              "E_coc_end": float(eb[-1]), "E_injected": 600.0},
        "bubble_jet_128x64": {"slope_zh": round(bj_slope, 4), "exact_bromberg2011": 0.6,
                              "E_coc_end": float(ej[-1]), "E_injected": 2000.0,
                              "theta_c_tr_max_deg": max(r["theta_c_tr_deg"] for r in bj)},
    }


# Full 51-run 96x48 production grid:
# (run_id, L_j, theta_j, v_j, hr, chi_cool, save_snap_name, save_ts)
RUN_SPEC = [
    # 5 matched jet-off controls
    ("off_hr015",            0.0,     30.0,  25.0, 0.15, 1e9, "", False),
    ("off_hr025",            0.0,     30.0,  25.0, 0.25, 1e9, "", True),
    ("off_hr040",            0.0,     30.0,  25.0, 0.40, 1e9, "", False),
    ("off_hr025_c01",        0.0,     30.0,  25.0, 0.25, 0.1, "", False),
    ("off_hr025_c05",        0.0,     30.0,  25.0, 0.25, 0.5, "", False),
    # Original 10 v_j=25 runs (v_j/v_in=50)
    ("L10_t15_hr25",         10.0,    15.0,  25.0, 0.25, 1e9, "", False),
    ("L50_t15_hr25",         50.0,    15.0,  25.0, 0.25, 1e9, "snap_breakout.csv", True),
    ("L300_t15_hr25",        300.0,   15.0,  25.0, 0.25, 1e9, "", False),
    ("L50_t30_hr25",         50.0,    30.0,  25.0, 0.25, 1e9, "", False),
    ("L300_t30_hr25",        300.0,   30.0,  25.0, 0.25, 1e9, "snap_trans.csv", True),
    ("L800_t45_hr25",        800.0,   45.0,  25.0, 0.25, 1e9, "snap_choked.csv", True),
    ("L300_t30_hr15",        300.0,   30.0,  25.0, 0.15, 1e9, "", False),
    ("L300_t30_hr40",        300.0,   30.0,  25.0, 0.40, 1e9, "", False),
    ("L300_t30_cool05",      300.0,   30.0,  25.0, 0.25, 0.5, "", False),
    ("L300_t30_cool01",      300.0,   30.0,  25.0, 0.25, 0.1, "", True),
    # 12 additional v_j=25 direct threshold tests & high-Pi_j limits
    ("L10844_t15_hr25",      10844.0, 15.0,  25.0, 0.25, 1e9, "", False),
    ("L1715_t30_hr25",       1715.0,  30.0,  25.0, 0.25, 1e9, "snap_heavy_v25.csv", True),
    ("L5000_t30_hr25",       5000.0,  30.0,  25.0, 0.25, 1e9, "", False),
    ("L50_t45_hr25",         50.0,    45.0,  25.0, 0.25, 1e9, "", False),
    ("L200_t45_hr25",        200.0,   45.0,  25.0, 0.25, 1e9, "", False),
    ("L1737_t45_hr25",       1737.0,  45.0,  25.0, 0.25, 1e9, "", False),
    ("L5000_t45_hr25",       5000.0,  45.0,  25.0, 0.25, 1e9, "", False),
    ("L15000_t45_hr25",      15000.0, 45.0,  25.0, 0.25, 1e9, "", False),
    ("L4000_t30_hr15",       4000.0,  30.0,  25.0, 0.15, 1e9, "", False),
    ("L1000_t30_hr40",       1000.0,  30.0,  25.0, 0.40, 1e9, "", False),
    ("L3000_t30_hr40",       3000.0,  30.0,  25.0, 0.40, 1e9, "", False),
    ("L6280_t30_cool01",     6280.0,  30.0,  25.0, 0.25, 0.1, "", False),
    # 16 light-jet v_j=50 runs (v_j/v_in=100)
    ("v50_Pi32p5_t15_hr25",  1600.0,  15.0,  50.0, 0.25, 1e9, "", False),
    ("v50_Pi69p7_t15_hr25",  3430.0,  15.0,  50.0, 0.25, 1e9, "", False),
    ("v50_Pi12p2_t30_hr25",  600.0,   30.0,  50.0, 0.25, 1e9, "", False),
    ("v50_Pi32p5_t30_hr25",  1600.0,  30.0,  50.0, 0.25, 1e9, "", False),
    ("v50_Pi50_t30_hr25",    2460.7,  30.0,  50.0, 0.25, 1e9, "", False),
    ("v50_Pi69p7_t30_hr25",  3430.0,  30.0,  50.0, 0.25, 1e9, "", True),
    ("v50_Pi140_t30_hr25",   6889.7,  30.0,  50.0, 0.25, 1e9, "", False),
    ("v50_Pi12p2_t45_hr25",  600.0,   45.0,  50.0, 0.25, 1e9, "", False),
    ("v50_Pi32p5_t45_hr25",  1600.0,  45.0,  50.0, 0.25, 1e9, "", False),
    ("v50_Pi40_t45_hr25",    1968.5,  45.0,  50.0, 0.25, 1e9, "", False),
    ("v50_Pi70p6_t45_hr25",  3474.0,  45.0,  50.0, 0.25, 1e9, "snap_choked_v50.csv", True),
    ("v50_Pi69p7_t30_hr15",  2058.0,  30.0,  50.0, 0.15, 1e9, "", False),
    ("v50_Pi200_t30_hr15",   5907.0,  30.0,  50.0, 0.15, 1e9, "", False),
    ("v50_Pi2_t30_hr40",     155.5,   30.0,  50.0, 0.40, 1e9, "", False),
    ("v50_Pi5_t30_hr40",     388.8,   30.0,  50.0, 0.40, 1e9, "", False),
    ("v50_Pi15p4_t30_hr40",  1200.0,  30.0,  50.0, 0.40, 1e9, "", False),
    ("v50_Pi69p7_t30_cool01",3430.0,  30.0,  50.0, 0.25, 0.1, "", False),
    ("v50_Pi200_t30_cool01", 9843.0,  30.0,  50.0, 0.25, 0.1, "", False),
    # 8 very-light-jet v_j=100 runs (v_j/v_in=200)
    ("v100_Pi1_t15_hr25",    98.43,   15.0, 100.0, 0.25, 1e9, "", False),
    ("v100_Pi5_t15_hr25",    492.1,   15.0, 100.0, 0.25, 1e9, "", False),
    ("v100_Pi25_t15_hr25",   2460.7,  15.0, 100.0, 0.25, 1e9, "", False),
    ("v100_Pi69p7_t15_hr25", 6860.0,  15.0, 100.0, 0.25, 1e9, "", False),
    ("v100_Pi200_t15_hr25",  19685.0, 15.0, 100.0, 0.25, 1e9, "", False),
    ("v100_Pi3_t30_hr25",    295.3,   30.0, 100.0, 0.25, 1e9, "", False),
    ("v100_Pi10_t30_hr25",   984.3,   30.0, 100.0, 0.25, 1e9, "", False),
    ("v100_Pi32p5_t30_hr25", 3200.0,  30.0, 100.0, 0.25, 1e9, "", False),
]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--skip-benchmarks", action="store_true")
    parser.add_argument("--skip-existing", action="store_true")
    parser.add_argument("--skip-conv", action="store_true")
    args = parser.parse_args()

    t_start = time.time()
    print("Compiling jet2d_hllc.cpp ...", flush=True)
    subprocess.run(["g++", "-O3", "-fopenmp", "-std=c++17",
                    os.path.join(HERE, "jet2d_hllc.cpp"), "-o", BIN, "-lm"], check=True)

    if not args.skip_benchmarks:
        bench = summarize_benchmarks()
        with open(os.path.join(HERE, "hydro_benchmarks.json"), "w") as f:
            json.dump(bench, f, indent=2)
        print("Benchmarks saved.", flush=True)

    baselines = {}
    summary = []
    nr, nt, r_in, r_out, M_j, beta, delta_p, v_in_frac, t_end = 96, 48, 1.0, 25.0, 10.0, 1.5, 0.1, 0.5, 6.0

    for rid, L_j, th_j, v_j, hr, chi, snap_name, save_ts in RUN_SPEC:
        out_csv = os.path.join(TMP, f"grid_{rid}.csv")
        snap_path = os.path.join(HERE, snap_name) if snap_name else ""
        if args.skip_existing and os.path.exists(out_csv) and (not snap_path or os.path.exists(snap_path)):
            dt_run = 0.0
        else:
            cmd = [BIN, "--mode", "jet", "--nr", str(nr), "--nt", str(nt),
                   "--r_in", str(r_in), "--r_out", str(r_out), "--gam", "1.6666667",
                   "--theta_j", str(th_j), "--L_j", str(L_j), "--v_j", str(v_j), "--M_j", str(M_j),
                   "--beta", str(beta), "--hr", str(hr), "--delta_p", str(delta_p),
                   "--chi_cool", str(chi), "--v_in_frac", str(v_in_frac),
                   "--t_end", str(t_end), "--cfl", "0.35", "--out", out_csv, "--n_diag", "30"]
            if snap_path:
                cmd += ["--snap", snap_path]
            dt_run = run_cmd(cmd)
        if save_ts:
            shutil.copy2(out_csv, os.path.join(HERE, f"ts_{rid}.csv"))
        rows = read_diag(out_csv)
        late = [r for r in rows if r["t"] >= 2.0]
        mean_r0 = float(np.mean([r["Mdot_in_r0"] for r in late]))
        mean_3r0 = float(np.mean([r["Mdot_in_3r0"] for r in late]))
        mean_r0_same = float(np.mean([r["Mdot_in_r0_gt_thj"] for r in late]))
        mean_3r0_same = float(np.mean([r["Mdot_in_3r0_gt_thj"] for r in late]))
        min_3r0 = float(np.min([r["Mdot_in_3r0"] for r in rows if r["t"] >= 0.5]))
        end_r0 = rows[-1]["Mdot_in_r0"]
        end_r0_same = rows[-1]["Mdot_in_r0_gt_thj"]
        brk = [r["t"] for r in rows if r["broken_out"] >= 0.5]
        t_brk = brk[0] if brk else -1.0
        th_c_p = max(r["theta_c_deg"] for r in rows)
        th_c_tr = max(r["theta_c_tr_deg"] for r in rows)
        E_max = max(r["E_cocoon"] for r in rows)

        key = (hr, "cool01" if chi < 0.2 else ("cool05" if chi < 1.0 else "ad"))
        if L_j == 0.0:
            baselines[key] = {
                "r0_full": mean_r0, "3r0_full": mean_3r0, "end_r0_full": end_r0,
                "r0_gt15": float(np.mean([r["Mdot_in_r0_gt15"] for r in late])),
                "r0_gt30": float(np.mean([r["Mdot_in_r0_gt30"] for r in late])),
                "r0_gt45": float(np.mean([r["Mdot_in_r0_gt45"] for r in late])),
                "3r0_gt15": float(np.mean([r["Mdot_in_3r0_gt15"] for r in late])),
                "3r0_gt30": float(np.mean([r["Mdot_in_3r0_gt30"] for r in late])),
                "3r0_gt45": float(np.mean([r["Mdot_in_3r0_gt45"] for r in late])),
                "end_r0_gt15": rows[-1]["Mdot_in_r0_gt15"],
                "end_r0_gt30": rows[-1]["Mdot_in_r0_gt30"],
                "end_r0_gt45": rows[-1]["Mdot_in_r0_gt45"],
            }
            f_r0, f_3r0, f_end = 1.0, 1.0, 1.0
            f_same_r0, f_same_3r0, f_same_end = 1.0, 1.0, 1.0
            noz_r0, noz_3r0 = 0.0, 0.0
        else:
            b = baselines[key]
            tag = f"gt{int(round(th_j))}"
            f_r0 = mean_r0 / max(b["r0_full"], 1e-12)
            f_3r0 = mean_3r0 / max(b["3r0_full"], 1e-12)
            f_end = end_r0 / max(b["end_r0_full"], 1e-12)
            f_same_r0 = mean_r0_same / max(b["r0_" + tag], 1e-12)
            f_same_3r0 = mean_3r0_same / max(b["3r0_" + tag], 1e-12)
            f_same_end = end_r0_same / max(b["end_r0_" + tag], 1e-12)
            noz_r0 = 1.0 - b["r0_" + tag] / max(b["r0_full"], 1e-12)
            noz_3r0 = 1.0 - b["3r0_" + tag] / max(b["3r0_full"], 1e-12)

        th_grid = np.linspace(0.0, 0.5 * math.pi, 400)
        w_tot = float(np.trapezoid(np.sin(th_grid) * np.exp(-(np.cos(th_grid) ** 2) / (2.0 * hr * hr)), th_grid))
        Pdot_eq0 = 4.0 * math.pi * (r_in**2) * w_tot * (v_in_frac**2)
        Pi_j = (L_j / v_j) / Pdot_eq0 if L_j > 0 else 0.0
        Lambda_E = 2.0 * Pi_j * (v_j / v_in_frac) if L_j > 0 else 0.0
        A_tot = 4.0 * math.pi * (r_in**2) * (1.0 - math.cos(math.radians(th_j)))
        rho_j_over_p = (L_j / (A_tot * 0.5 * v_j**3)) / delta_p if L_j > 0 else 0.0
        summary.append({
            "run_id": rid, "nr": nr, "nt": nt, "r_in": r_in, "r_out": r_out,
            "L_j": L_j, "theta_j_deg": th_j, "v_j": v_j, "v_j_over_v_in": round(v_j / v_in_frac, 1),
            "hr": hr, "beta": beta, "delta_p": delta_p,
            "chi_cool": "inf" if chi > 1e5 else chi, "v_in_frac": v_in_frac,
            "t_end": t_end, "Pi_j": round(Pi_j, 3), "Lambda_E": round(Lambda_E, 1),
            "rho_j_over_polar": round(rho_j_over_p, 4),
            "t_break": round(t_brk, 3), "broken_out": int(t_brk > 0),
            "theta_c_p_max_deg": round(th_c_p, 1), "theta_c_tr_max_deg": round(th_c_tr, 1),
            "E_coc_max": round(E_max, 2),
            "Mdot_r0_mean": round(mean_r0, 4), "Mdot_3r0_mean": round(mean_3r0, 4),
            "Mdot_r0_same_mean": round(mean_r0_same, 4), "Mdot_3r0_same_mean": round(mean_3r0_same, 4),
            "f_in_supp_r0": round(f_r0, 4), "f_in_supp_3r0": round(f_3r0, 4),
            "f_in_end_r0": round(f_end, 4),
            "f_in_same_r0": round(f_same_r0, 4), "f_in_same_3r0": round(f_same_3r0, 4),
            "f_in_same_end_r0": round(f_same_end, 4),
            "off_nozzle_frac_r0": round(noz_r0, 4), "off_nozzle_frac_3r0": round(noz_3r0, 4),
            "min_Mdot_3r0": round(min_3r0, 4),
            "runtime_s": round(dt_run, 1),
        })
        print(f"  [{rid:22s}] v={v_j:5.1f} Pi={Pi_j:6.2f} rho/p={rho_j_over_p:6.3f} "
              f"f0_full={f_r0:.4f} f0_same={f_same_r0:.4f} f3_same={f_same_3r0:.4f}", flush=True)

    with open(os.path.join(HERE, "hydro_grid_summary.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(summary[0].keys()))
        w.writeheader()
        w.writerows(summary)

    if not args.skip_conv:
        conv_rows = []
        for (cnr, cnt, ct) in [(96, 48, 3.0), (128, 64, 3.0), (256, 128, 3.0)]:
            cout = os.path.join(TMP, f"conv_{cnr}x{cnt}.csv")
            cmd = [BIN, "--mode", "jet", "--nr", str(cnr), "--nt", str(cnt),
                   "--r_in", "1.0", "--r_out", "25.0", "--gam", "1.6666667",
                   "--theta_j", "30.0", "--L_j", "300.0", "--v_j", "25.0", "--M_j", "10.0",
                   "--beta", "1.5", "--hr", "0.25", "--delta_p", "0.1", "--chi_cool", "1e9",
                   "--v_in_frac", "0.5", "--t_end", str(ct), "--cfl", "0.35", "--out", cout, "--n_diag", "20"]
            if cnr == 128:
                cmd += ["--snap", os.path.join(HERE, "snap_trans_128x64.csv")]
            dt_run = run_cmd(cmd)
            rows = read_diag(cout)
            win = [r for r in rows if r["t"] >= 1.5]
            brk = [r["t"] for r in rows if r["broken_out"] >= 0.5]
            conv_rows.append({
                "case": "L300_t30_hr25_v25",
                "grid": f"{cnr}x{cnt}", "cells_across_theta_j": round(30.0 / (90.0 / cnt), 1),
                "t_end": ct, "t_break": round(brk[0] if brk else -1.0, 3),
                "r_head_end": round(rows[-1]["r_head"], 3),
                "theta_c_tr_max_deg": round(max(r["theta_c_tr_deg"] for r in rows), 2),
                "Mdot_r0_mean": round(float(np.mean([r["Mdot_in_r0"] for r in win])), 4),
                "Mdot_3r0_mean": round(float(np.mean([r["Mdot_in_3r0"] for r in win])), 4),
                "f_in_same_r0": -1.0,
                "E_coc_end": round(rows[-1]["E_cocoon"], 2),
                "runtime_s": round(dt_run, 1),
            })
        ref = conv_rows[-1]
        for r in conv_rows:
            r["rel_diff_Mdot_r0_vs_ref"] = round(abs(r["Mdot_r0_mean"] - ref["Mdot_r0_mean"]) / ref["Mdot_r0_mean"], 4)
            r["rel_diff_E_coc_vs_ref"] = round(abs(r["E_coc_end"] - ref["E_coc_end"]) / ref["E_coc_end"], 4)

        # Light-jet choked convergence (v50_Pi69p7_t30_hr25, t<=6.0)
        conv_v50 = []
        for (cnr, cnt) in [(96, 48), (128, 64)]:
            oout = os.path.join(TMP, f"conv_v50_off_{cnr}x{cnt}.csv")
            jout = os.path.join(TMP, f"conv_v50_jet_{cnr}x{cnt}.csv")
            run_cmd([BIN, "--mode", "jet", "--nr", str(cnr), "--nt", str(cnt),
                     "--r_in", "1.0", "--r_out", "25.0", "--gam", "1.6666667",
                     "--theta_j", "30.0", "--L_j", "0.0", "--v_j", "25.0", "--M_j", "10.0",
                     "--beta", "1.5", "--hr", "0.25", "--delta_p", "0.1", "--chi_cool", "1e9",
                     "--v_in_frac", "0.5", "--t_end", "6.0", "--cfl", "0.35", "--out", oout, "--n_diag", "30"])
            dt_run = run_cmd([BIN, "--mode", "jet", "--nr", str(cnr), "--nt", str(cnt),
                              "--r_in", "1.0", "--r_out", "25.0", "--gam", "1.6666667",
                              "--theta_j", "30.0", "--L_j", "3430.0", "--v_j", "50.0", "--M_j", "10.0",
                              "--beta", "1.5", "--hr", "0.25", "--delta_p", "0.1", "--chi_cool", "1e9",
                              "--v_in_frac", "0.5", "--t_end", "6.0", "--cfl", "0.35", "--out", jout, "--n_diag", "30"])
            orows = [r for r in read_diag(oout) if r["t"] >= 2.0]
            jrows = read_diag(jout)
            jlate = [r for r in jrows if r["t"] >= 2.0]
            brk = [r["t"] for r in jrows if r["broken_out"] >= 0.5]
            m0 = float(np.mean([r["Mdot_in_r0_gt_thj"] for r in jlate]))
            o0 = float(np.mean([r["Mdot_in_r0_gt30"] for r in orows]))
            m3 = float(np.mean([r["Mdot_in_3r0_gt_thj"] for r in jlate]))
            conv_v50.append({
                "case": "v50_Pi69p7_t30_hr25",
                "grid": f"{cnr}x{cnt}", "cells_across_theta_j": round(30.0 / (90.0 / cnt), 1),
                "t_end": 6.0, "t_break": round(brk[0] if brk else -1.0, 3),
                "r_head_end": round(jrows[-1]["r_head"], 3),
                "theta_c_tr_max_deg": round(max(r["theta_c_tr_deg"] for r in jrows), 2),
                "Mdot_r0_mean": round(m0, 4),
                "Mdot_3r0_mean": round(m3, 4),
                "f_in_same_r0": round(m0 / o0, 4),
                "E_coc_end": round(jrows[-1]["E_cocoon"], 2),
                "runtime_s": round(dt_run, 1),
            })
        ref50 = conv_v50[-1]
        for r in conv_v50:
            r["rel_diff_Mdot_r0_vs_ref"] = round(abs(r["f_in_same_r0"] - ref50["f_in_same_r0"]) / ref50["f_in_same_r0"], 4)
            r["rel_diff_E_coc_vs_ref"] = round(abs(r["E_coc_end"] - ref50["E_coc_end"]) / ref50["E_coc_end"], 4)

        # Ultra-light jet convergence (v100_Pi5_t15_hr25, t<=6.0)
        conv_v100 = []
        for (cnr, cnt) in [(96, 48), (128, 64)]:
            oout = os.path.join(TMP, f"conv_v50_off_{cnr}x{cnt}.csv")
            jout = os.path.join(TMP, f"conv_v100_jet_{cnr}x{cnt}.csv")
            dt_run = run_cmd([BIN, "--mode", "jet", "--nr", str(cnr), "--nt", str(cnt),
                              "--r_in", "1.0", "--r_out", "25.0", "--gam", "1.6666667",
                              "--theta_j", "15.0", "--L_j", "492.1", "--v_j", "100.0", "--M_j", "10.0",
                              "--beta", "1.5", "--hr", "0.25", "--delta_p", "0.1", "--chi_cool", "1e9",
                              "--v_in_frac", "0.5", "--t_end", "6.0", "--cfl", "0.35", "--out", jout, "--n_diag", "30"])
            orows = [r for r in read_diag(oout) if r["t"] >= 2.0]
            jrows = read_diag(jout)
            jlate = [r for r in jrows if r["t"] >= 2.0]
            brk = [r["t"] for r in jrows if r["broken_out"] >= 0.5]
            m0 = float(np.mean([r["Mdot_in_r0_gt_thj"] for r in jlate]))
            o0 = float(np.mean([r["Mdot_in_r0_gt15"] for r in orows]))
            m3 = float(np.mean([r["Mdot_in_3r0_gt_thj"] for r in jlate]))
            conv_v100.append({
                "case": "v100_Pi5_t15_hr25",
                "grid": f"{cnr}x{cnt}", "cells_across_theta_j": round(15.0 / (90.0 / cnt), 1),
                "t_end": 6.0, "t_break": round(brk[0] if brk else -1.0, 3),
                "r_head_end": round(jrows[-1]["r_head"], 3),
                "theta_c_tr_max_deg": round(max(r["theta_c_tr_deg"] for r in jrows), 2),
                "Mdot_r0_mean": round(m0, 4),
                "Mdot_3r0_mean": round(m3, 4),
                "f_in_same_r0": round(m0 / o0, 4),
                "E_coc_end": round(jrows[-1]["E_cocoon"], 2),
                "runtime_s": round(dt_run, 1),
            })
        ref100 = conv_v100[-1]
        for r in conv_v100:
            r["rel_diff_Mdot_r0_vs_ref"] = round(abs(r["f_in_same_r0"] - ref100["f_in_same_r0"]) / ref100["f_in_same_r0"], 4)
            r["rel_diff_E_coc_vs_ref"] = round(abs(r["E_coc_end"] - ref100["E_coc_end"]) / ref100["E_coc_end"], 4)

        all_conv = conv_rows + conv_v50 + conv_v100
        with open(os.path.join(HERE, "hydro_convergence.csv"), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(all_conv[0].keys()))
            w.writeheader()
            w.writerows(all_conv)
    print(f"ALL HYDRO DONE in {(time.time() - t_start)/60.0:.2f} min.", flush=True)


if __name__ == "__main__":
    main()
