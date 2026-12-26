"""Compile and run PC-002282 2D axisymmetric HLLC hydro benchmarks, 14-run nucleus grid,
and 3-level resolution convergence (strictly <= 2 CPU cores via OMP_NUM_THREADS=2).
"""
from __future__ import annotations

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
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
TMP = os.path.join(ROOT, ".tmp")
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
    subprocess.run(args, check=True, env=env, cwd=ROOT)
    return time.time() - t0


def read_diag(path: str) -> list[dict[str, float]]:
    with open(path) as f:
        return [{k: float(v) for k, v in r.items()} for r in csv.DictReader(f)]


def summarize_benchmarks() -> dict:
    # Assumes benchmarks already exist in .tmp (re-runs any missing ones)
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

    # Copy compact benchmark CSVs to work/PC-002282/ for plotting & audit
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


def main():
    t_start = time.time()
    print("Compiling jet2d_hllc.cpp ...", flush=True)
    subprocess.run(["g++", "-O3", "-fopenmp", "-std=c++17",
                    os.path.join(HERE, "jet2d_hllc.cpp"), "-o", BIN, "-lm"], check=True)

    bench = summarize_benchmarks()
    with open(os.path.join(HERE, "hydro_benchmarks.json"), "w") as f:
        json.dump(bench, f, indent=2)
    print("Benchmarks saved:", json.dumps(bench), flush=True)

    # 15-run 96x48 production grid (theta_j >= 15 deg => >= 8 angular cells across every jet!)
    runs = [
        # (run_id, L_j, theta_j, hr, chi_cool, save_snap_name, save_ts)
        ("off_hr015",       0.0,   30.0, 0.15, 1e9, "", False),
        ("off_hr025",       0.0,   30.0, 0.25, 1e9, "", True),
        ("off_hr040",       0.0,   30.0, 0.40, 1e9, "", False),
        ("off_hr025_c01",   0.0,   30.0, 0.25, 0.1, "", False),
        ("off_hr025_c05",   0.0,   30.0, 0.25, 0.5, "", False),
        ("L10_t15_hr25",    10.0,  15.0, 0.25, 1e9, "", False),
        ("L50_t15_hr25",    50.0,  15.0, 0.25, 1e9, "snap_breakout.csv", True),
        ("L300_t15_hr25",   300.0, 15.0, 0.25, 1e9, "", False),
        ("L50_t30_hr25",    50.0,  30.0, 0.25, 1e9, "", False),
        ("L300_t30_hr25",   300.0, 30.0, 0.25, 1e9, "snap_trans.csv", True),
        ("L800_t45_hr25",   800.0, 45.0, 0.25, 1e9, "snap_choked.csv", True),
        ("L300_t30_hr15",   300.0, 30.0, 0.15, 1e9, "", False),
        ("L300_t30_hr40",   300.0, 30.0, 0.40, 1e9, "", False),
        ("L300_t30_cool05", 300.0, 30.0, 0.25, 0.5, "", False),
        ("L300_t30_cool01", 300.0, 30.0, 0.25, 0.1, "", True),
    ]
    baselines = {}
    summary = []
    nr, nt, r_in, r_out, v_j, M_j, beta, delta_p, v_in_frac, t_end = 96, 48, 1.0, 25.0, 25.0, 10.0, 1.5, 0.1, 0.5, 6.0

    for rid, L_j, th_j, hr, chi, snap_name, save_ts in runs:
        out_csv = os.path.join(TMP, f"grid_{rid}.csv")
        cmd = [BIN, "--mode", "jet", "--nr", str(nr), "--nt", str(nt),
               "--r_in", str(r_in), "--r_out", str(r_out), "--gam", "1.6666667",
               "--theta_j", str(th_j), "--L_j", str(L_j), "--v_j", str(v_j), "--M_j", str(M_j),
               "--beta", str(beta), "--hr", str(hr), "--delta_p", str(delta_p),
               "--chi_cool", str(chi), "--v_in_frac", str(v_in_frac),
               "--t_end", str(t_end), "--cfl", "0.35", "--out", out_csv, "--n_diag", "30"]
        snap_path = os.path.join(HERE, snap_name) if snap_name else ""
        if snap_path:
            cmd += ["--snap", snap_path]
        dt_run = run_cmd(cmd)
        if save_ts:
            shutil.copy2(out_csv, os.path.join(HERE, f"ts_{rid}.csv"))
        rows = read_diag(out_csv)
        late = [r for r in rows if r["t"] >= 2.0]
        mean_r0 = float(np.mean([r["Mdot_in_r0"] for r in late]))
        mean_3r0 = float(np.mean([r["Mdot_in_3r0"] for r in late]))
        min_3r0 = float(np.min([r["Mdot_in_3r0"] for r in rows if r["t"] >= 0.5]))
        end_r0 = rows[-1]["Mdot_in_r0"]
        brk = [r["t"] for r in rows if r["broken_out"] >= 0.5]
        t_brk = brk[0] if brk else -1.0
        th_c_p = max(r["theta_c_deg"] for r in rows)
        th_c_tr = max(r["theta_c_tr_deg"] for r in rows)
        E_max = max(r["E_cocoon"] for r in rows)

        if L_j == 0.0:
            key = (hr, "cool01" if chi < 0.2 else ("cool05" if chi < 1.0 else "ad"))
            baselines[key] = (mean_r0, mean_3r0, end_r0)
            f_r0, f_3r0, f_end = 1.0, 1.0, 1.0
        else:
            key = (hr, "cool01" if chi < 0.2 else ("cool05" if chi < 1.0 else "ad"))
            b0, b3, be = baselines[key]
            f_r0 = mean_r0 / max(b0, 1e-12)
            f_3r0 = mean_3r0 / max(b3, 1e-12)
            f_end = end_r0 / max(be, 1e-12)

        # Compute Pi_j matching cocoon_and_growth.py
        th_grid = np.linspace(0.0, 0.5 * math.pi, 400)
        w_tot = float(np.trapezoid(np.sin(th_grid) * np.exp(-(np.cos(th_grid) ** 2) / (2.0 * hr * hr)), th_grid))
        Pdot_eq0 = 4.0 * math.pi * (r_in**2) * w_tot * (v_in_frac**2)
        Pi_j = (L_j / v_j) / Pdot_eq0 if L_j > 0 else 0.0
        A_tot = 4.0 * math.pi * (r_in**2) * (1.0 - math.cos(math.radians(th_j)))
        rho_j_over_p = (L_j / (A_tot * 0.5 * v_j**3)) / delta_p if L_j > 0 else 0.0
        summary.append({
            "run_id": rid, "nr": nr, "nt": nt, "r_in": r_in, "r_out": r_out,
            "L_j": L_j, "theta_j_deg": th_j, "v_j": v_j, "hr": hr, "beta": beta,
            "delta_p": delta_p, "chi_cool": "inf" if chi > 1e5 else chi, "v_in_frac": v_in_frac,
            "t_end": t_end, "Pi_j": round(Pi_j, 3), "rho_j_over_polar": round(rho_j_over_p, 4),
            "t_break": round(t_brk, 3), "broken_out": int(t_brk > 0),
            "theta_c_p_max_deg": round(th_c_p, 1), "theta_c_tr_max_deg": round(th_c_tr, 1),
            "E_coc_max": round(E_max, 2),
            "Mdot_r0_mean": round(mean_r0, 4), "Mdot_3r0_mean": round(mean_3r0, 4),
            "f_in_supp_r0": round(f_r0, 4), "f_in_supp_3r0": round(f_3r0, 4),
            "f_in_end_r0": round(f_end, 4), "min_Mdot_3r0": round(min_3r0, 4),
            "runtime_s": round(dt_run, 1),
        })
        print(f"  [{rid:16s}] {dt_run:5.1f}s Pi={Pi_j:5.2f} rho_j/p={rho_j_over_p:.3f} t_brk={t_brk:4.2f} th_tr={th_c_tr:4.1f} f_r0={f_r0:.3f} f_3r0={f_3r0:.3f} f_end={f_end:.3f}", flush=True)

    with open(os.path.join(HERE, "hydro_grid_summary.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(summary[0].keys()))
        w.writeheader()
        w.writerows(summary)

    # 3-level resolution convergence on L300_t30_hr25 at matched t_end=3.0 (saves 2D 128x64 snap too)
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
            "grid": f"{cnr}x{cnt}", "cells_across_theta_j": round(30.0 / (90.0 / cnt), 1),
            "t_end": ct, "t_break": round(brk[0] if brk else -1.0, 3),
            "r_head_end": round(rows[-1]["r_head"], 3),
            "theta_c_tr_max_deg": round(max(r["theta_c_tr_deg"] for r in rows), 2),
            "Mdot_r0_mean_1p5_3": round(float(np.mean([r["Mdot_in_r0"] for r in win])), 4),
            "Mdot_3r0_mean_1p5_3": round(float(np.mean([r["Mdot_in_3r0"] for r in win])), 4),
            "E_coc_end": round(rows[-1]["E_cocoon"], 2),
            "runtime_s": round(dt_run, 1),
        })
        print(f"  [CONV {cnr}x{cnt}] {dt_run:5.1f}s cells/thj={conv_rows[-1]['cells_across_theta_j']} t_brk={conv_rows[-1]['t_break']} Mdot_r0={conv_rows[-1]['Mdot_r0_mean_1p5_3']} E_coc={conv_rows[-1]['E_coc_end']}", flush=True)

    ref = conv_rows[-1]
    for r in conv_rows:
        r["rel_diff_Mdot_r0_vs_256"] = round(abs(r["Mdot_r0_mean_1p5_3"] - ref["Mdot_r0_mean_1p5_3"]) / ref["Mdot_r0_mean_1p5_3"], 4)
        r["rel_diff_E_coc_vs_256"] = round(abs(r["E_coc_end"] - ref["E_coc_end"]) / ref["E_coc_end"], 4)
    with open(os.path.join(HERE, "hydro_convergence.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(conv_rows[0].keys()))
        w.writeheader()
        w.writerows(conv_rows)
    print(f"ALL HYDRO DONE in {(time.time() - t_start)/60.0:.2f} min.", flush=True)


if __name__ == "__main__":
    main()
