"""Compile and run PC-002282 (Round-2 Revised) 2.5D axisymmetric HLLC hydro suite:
  - 5 analytic/self-similar benchmarks (Sod, Sedov, Bondi, iso wind bubble, collimated jet)
  - 5 exact rotationally + pressure-supported self-similar accreting flattened-disk controls
    (H/R = 0.15, 0.25, 0.40; adiabatic & cooled chi_cool = 0.5, 0.1; run to t = 40 t_ff)
  - 28 96x48 jet runs across v_j/v_in,0 = 50, 100, 200 (v_j = 12.5, 25, 50 at v_in,0 = 0.25),
    run to t = 20 t_ff with 8 key runs extended to t = 40 t_ff to test late-time stationarity
  - Resolution convergence (96x48 -> 128x64 on heavy v_j=12.5 & light v_j=25 runs) and
    outer-boundary sensitivity check (r_out = 50, 118x48 to t = 40 t_ff)
Strictly <= 2 CPU cores via ThreadPoolExecutor(max_workers=2) on single-threaded binary.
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
from concurrent.futures import ThreadPoolExecutor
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
    t0 = time.time()
    subprocess.run(args, check=True, stdout=subprocess.DEVNULL)
    return time.time() - t0


def read_diag(path: str) -> list[dict[str, float]]:
    with open(path) as f:
        return [{k: float(v) for k, v in r.items()} for r in csv.DictReader(f)]


def disk_inflow_Pdot0(hr: float, v_in_frac: float = 0.25, beta: float = 1.5, delta_p: float = 0.1, r_in: float = 1.0) -> tuple[float, float, float]:
    """Exact analytic initial Mdot_in(r0), Pdot_in(r0) = Mdot_in(r0)*v_in,0, and sin^n exponent n."""
    f_infall = 1.0 - 0.5 * v_in_frac * v_in_frac
    n_exp = f_infall / (hr * hr) - (beta + 1.0)
    th = np.linspace(0.0, 0.5 * math.pi, 2000)
    f_ang = delta_p + (1.0 - delta_p) * (np.sin(th) ** n_exp)
    w_tot = float(np.trapezoid(np.sin(th) * f_ang, th))
    Mdot0 = 4.0 * math.pi * (r_in ** 2) * w_tot * v_in_frac
    Pdot0 = Mdot0 * v_in_frac
    return Mdot0, Pdot0, n_exp


def Lj_from_Pi(Pi_target: float, v_j: float, hr: float, v_in_frac: float = 0.25) -> float:
    _, Pdot0, _ = disk_inflow_Pdot0(hr, v_in_frac=v_in_frac)
    return round(Pi_target * Pdot0 * v_j, 3)


def summarize_benchmarks() -> dict:
    bench_cmds = [
        (os.path.join(TMP, "b_sod_snap.csv"),
         [BIN, "--mode", "sod", "--nr", "400", "--nt", "1", "--r_in", "0.0", "--r_out", "1.0",
          "--gam", "1.4", "--t_end", "0.2", "--out", os.path.join(TMP, "b_sod.csv"),
          "--snap", os.path.join(TMP, "b_sod_snap.csv")]),
        (os.path.join(TMP, "b_sedov.csv"),
         [BIN, "--mode", "sedov", "--nr", "128", "--nt", "16", "--r_in", "0.0", "--r_out", "0.6",
          "--gam", "1.4", "--t_end", "0.05", "--cfl", "0.3", "--out", os.path.join(TMP, "b_sedov.csv"), "--n_diag", "40"]),
        (os.path.join(TMP, "b_bondi.csv"),
         [BIN, "--mode", "bondi", "--nr", "128", "--nt", "8", "--r_in", "0.15", "--r_out", "4.0",
          "--gam", "1.5", "--t_end", "4.0", "--cfl", "0.3", "--out", os.path.join(TMP, "b_bondi.csv"), "--n_diag", "20"]),
        (os.path.join(TMP, "b_biso.csv"),
         [BIN, "--mode", "bubble", "--nr", "128", "--nt", "32", "--r_in", "1.0", "--r_out", "40.0",
          "--gam", "1.6666667", "--theta_j", "90.0", "--L_j", "50.0", "--v_j", "10.0", "--M_j", "10.0",
          "--t_end", "12.0", "--cfl", "0.3", "--out", os.path.join(TMP, "b_biso.csv"), "--n_diag", "40"]),
        (os.path.join(TMP, "b_bjet.csv"),
         [BIN, "--mode", "bubble", "--nr", "128", "--nt", "64", "--r_in", "1.0", "--r_out", "40.0",
          "--gam", "1.3333333", "--theta_j", "15.0", "--L_j", "200.0", "--v_j", "15.0", "--M_j", "10.0",
          "--t_end", "10.0", "--cfl", "0.3", "--out", os.path.join(TMP, "b_bjet.csv"), "--n_diag", "40"]),
    ]
    todo = [cmd for path, cmd in bench_cmds if not os.path.exists(path)]
    if todo:
        with ThreadPoolExecutor(max_workers=2) as ex:
            list(ex.map(run_cmd, todo))

    sod = read_diag(os.path.join(TMP, "b_sod_snap.csv"))
    xs = np.array([r["x"] for r in sod])
    ex = exact_sod(xs)
    l1 = {k: float(np.mean(np.abs(np.array([r[k] for r in sod]) - ex[:, j]))) for j, k in enumerate(["rho", "vx", "p"])}

    sed = read_diag(os.path.join(TMP, "b_sedov.csv"))
    ts, rs, es = np.array([r["t"] for r in sed]), np.array([r["r_shock"] for r in sed]), np.array([r["E_tot"] for r in sed])
    ms = ts >= 0.005
    sed_slope = float(np.polyfit(np.log(ts[ms]), np.log(rs[ms]), 1)[0])

    bon = read_diag(os.path.join(TMP, "b_bondi.csv"))
    bi = read_diag(os.path.join(TMP, "b_biso.csv"))
    tb, rb, eb = np.array([r["t"] for r in bi]), np.array([r["r_head"] for r in bi]), np.array([r["E_cocoon"] for r in bi])
    mb = (tb >= 2.0) & (tb <= 11.0) & (rb < 35.0)
    bi_slope = float(np.polyfit(np.log(tb[mb]), np.log(rb[mb]), 1)[0])

    bj = read_diag(os.path.join(TMP, "b_bjet.csv"))
    tj, rj, ej = np.array([r["t"] for r in bj]), np.array([r["r_head"] for r in bj]), np.array([r["E_cocoon"] for r in bj])
    mj = (tj >= 1.5) & (tj <= 9.0) & (rj < 34.0)
    bj_slope = float(np.polyfit(np.log(tj[mj]), np.log(rj[mj]), 1)[0])

    shutil.copy2(os.path.join(TMP, "b_sod_snap.csv"), os.path.join(HERE, "bench_sod_snap.csv"))
    shutil.copy2(os.path.join(TMP, "b_biso.csv"), os.path.join(HERE, "bench_bubble_iso.csv"))
    shutil.copy2(os.path.join(TMP, "b_bjet.csv"), os.path.join(HERE, "bench_bubble_jet.csv"))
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


# 38-run 96x48 rotating-disk production grid (v_in_frac = 0.25, cfl = 0.45):
# (run_id, Pi_target, theta_j, v_j, hr, chi_cool, t_end, save_snap_name, save_ts)
RUN_SPEC = [
    # 5 matched jet-off controls (all run to t = 40 t_ff to verify disk-structure maintenance)
    ("off_hr015",                0.0,   30.0, 12.5, 0.15, 1e9, 40.0, "snap_off_hr015.csv", True),
    ("off_hr025",                0.0,   30.0, 12.5, 0.25, 1e9, 40.0, "snap_off_hr025.csv", True),
    ("off_hr040",                0.0,   30.0, 12.5, 0.40, 1e9, 40.0, "snap_off_hr040.csv", True),
    ("off_hr025_c05",            0.0,   30.0, 12.5, 0.25, 0.5, 40.0, "",                   False),
    ("off_hr025_c01",            0.0,   30.0, 12.5, 0.25, 0.1, 40.0, "",                   True),

    # Velocity regime A: v_j = 12.5 (v_j/v_in,0 = 50; heavy ballistic at high Pi_j) -- 16 runs
    ("v12p5_Pi2_t15_hr25",       2.0,   15.0, 12.5, 0.25, 1e9, 20.0, "snap_breakout.csv",  True),
    ("v12p5_Pi69p7_t15_hr25",    69.7,  15.0, 12.5, 0.25, 1e9, 20.0, "",                   False),
    ("v12p5_Pi440p7_t15_hr25",   440.7, 15.0, 12.5, 0.25, 1e9, 40.0, "",                   True),
    ("v12p5_Pi12p2_t30_hr25",    12.2,  30.0, 12.5, 0.25, 1e9, 20.0, "snap_trans.csv",     True),
    ("v12p5_Pi69p7_t30_hr25",    69.7,  30.0, 12.5, 0.25, 1e9, 40.0, "snap_heavy_v25.csv", True),
    ("v12p5_Pi203p2_t30_hr25",   203.2, 30.0, 12.5, 0.25, 1e9, 20.0, "",                   False),
    ("v12p5_Pi8p1_t45_hr25",     8.1,   45.0, 12.5, 0.25, 1e9, 20.0, "",                   False),
    ("v12p5_Pi32p5_t45_hr25",    32.5,  45.0, 12.5, 0.25, 1e9, 20.0, "",                   False),
    ("v12p5_Pi70p6_t45_hr25",    70.6,  45.0, 12.5, 0.25, 1e9, 40.0, "",                   True),
    ("v12p5_Pi203p2_t45_hr25",   203.2, 45.0, 12.5, 0.25, 1e9, 40.0, "",                   True),
    ("v12p5_Pi20p3_t30_hr15",    20.3,  30.0, 12.5, 0.15, 1e9, 20.0, "",                   False),
    ("v12p5_Pi270p9_t30_hr15",   270.9, 30.0, 12.5, 0.15, 1e9, 20.0, "",                   False),
    ("v12p5_Pi7p7_t30_hr40",     7.7,   30.0, 12.5, 0.40, 1e9, 20.0, "",                   False),
    ("v12p5_Pi25p7_t30_hr40",    25.7,  30.0, 12.5, 0.40, 1e9, 40.0, "",                   True),
    ("v12p5_Pi69p7_t30_cool01",  69.7,  30.0, 12.5, 0.25, 0.1, 40.0, "",                   True),
    ("v12p5_Pi255p2_t30_cool01", 255.2, 30.0, 12.5, 0.25, 0.1, 20.0, "",                   False),

    # Velocity regime B: v_j = 25.0 (v_j/v_in,0 = 100; light jets) -- 10 runs
    ("v25_Pi69p7_t15_hr25",      69.7,  15.0, 25.0, 0.25, 1e9, 20.0, "",                   False),
    ("v25_Pi12p2_t30_hr25",      12.2,  30.0, 25.0, 0.25, 1e9, 20.0, "",                   False),
    ("v25_Pi32p5_t30_hr25",      32.5,  30.0, 25.0, 0.25, 1e9, 20.0, "",                   False),
    ("v25_Pi69p7_t30_hr25",      69.7,  30.0, 25.0, 0.25, 1e9, 40.0, "",                   True),
    ("v25_Pi140_t30_hr25",       140.0, 30.0, 25.0, 0.25, 1e9, 20.0, "",                   False),
    ("v25_Pi12p2_t45_hr25",      12.2,  45.0, 25.0, 0.25, 1e9, 20.0, "",                   False),
    ("v25_Pi70p6_t45_hr25",      70.6,  45.0, 25.0, 0.25, 1e9, 40.0, "snap_choked_v50.csv",True),
    ("v25_Pi200_t30_hr15",       200.0, 30.0, 25.0, 0.15, 1e9, 20.0, "",                   False),
    ("v25_Pi15p4_t30_hr40",      15.4,  30.0, 25.0, 0.40, 1e9, 20.0, "",                   False),
    ("v25_Pi69p7_t30_cool01",    69.7,  30.0, 25.0, 0.25, 0.1, 20.0, "",                   True),

    # Velocity regime C: v_j = 50.0 (v_j/v_in,0 = 200; hyper-light jets) -- 2 runs
    ("v50_Pi1_t15_hr25",         1.0,   15.0, 50.0, 0.25, 1e9, 20.0, "",                   False),
    ("v50_Pi5_t15_hr25",         5.0,   15.0, 50.0, 0.25, 1e9, 20.0, "",                   False),
]


def win_stats(rows: list[dict], ctrl_t: np.ndarray, ctrl_m: np.ndarray, col: str, t0: float, t1: float) -> tuple[float, float]:
    sub = [r for r in rows if t0 <= r["t"] <= t1 + 1e-9]
    if not sub:
        return -1.0, -1.0
    ts = np.array([r["t"] for r in sub])
    vals = np.array([r[col] for r in sub])
    ref = np.interp(ts, ctrl_t, ctrl_m)
    ratio = vals / np.maximum(ref, 1e-12)
    return float(np.mean(ratio)), float(np.std(ratio))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--skip-benchmarks", action="store_true")
    parser.add_argument("--skip-existing", action="store_true")
    parser.add_argument("--skip-conv", action="store_true")
    args = parser.parse_args()

    t_start = time.time()
    print("Compiling jet2d_hllc.cpp (single-threaded for 2-core parallel suite) ...", flush=True)
    subprocess.run(["g++", "-O3", "-march=native", "-fno-math-errno", "-std=c++17",
                    os.path.join(HERE, "jet2d_hllc.cpp"), "-o", BIN, "-lm"], check=True)

    bench = {}
    if not args.skip_benchmarks:
        bench = summarize_benchmarks()
        print("Analytic benchmarks completed.", flush=True)

    nr, nt, r_in, r_out, M_j, beta, delta_p, v_in_frac, cfl = 96, 48, 1.0, 25.0, 10.0, 1.5, 0.1, 0.25, 0.45

    def launch_spec(spec):
        rid, pi_tgt, th_j, v_j, hr, chi, t_end, snap_name, _ = spec
        L_j = 0.0 if pi_tgt <= 0.0 else Lj_from_Pi(pi_tgt, v_j, hr, v_in_frac)
        out_csv = os.path.join(TMP, f"rotgrid_{rid}.csv")
        snap_path = os.path.join(HERE, snap_name) if snap_name else ""
        n_diag = int(round(t_end * 4))
        if args.skip_existing and os.path.exists(out_csv) and (not snap_path or os.path.exists(snap_path)):
            return rid, L_j, 0.0
        cmd = [BIN, "--mode", "jet", "--nr", str(nr), "--nt", str(nt),
               "--r_in", str(r_in), "--r_out", str(r_out), "--gam", "1.6666667",
               "--theta_j", str(th_j), "--L_j", str(L_j), "--v_j", str(v_j), "--M_j", str(M_j),
               "--beta", str(beta), "--hr", str(hr), "--delta_p", str(delta_p),
               "--chi_cool", str(chi), "--T_eq_fac", "1.0", "--v_in_frac", str(v_in_frac),
               "--t_end", str(t_end), "--cfl", str(cfl), "--out", out_csv, "--n_diag", str(n_diag)]
        if snap_path:
            cmd += ["--snap", snap_path]
        dt_run = run_cmd(cmd)
        print(f"  done [{rid:26s}] L_j={L_j:8.2f} t_end={t_end:4.1f} in {dt_run:5.1f}s", flush=True)
        return rid, L_j, dt_run

    # Run all 38 grid simulations in parallel pairs (strictly 2 CPU cores)
    print(f"Running {len(RUN_SPEC)} rotating-disk simulations on 2 cores ...", flush=True)
    with ThreadPoolExecutor(max_workers=2) as ex:
        run_results = dict((rid, (Lj, dt)) for rid, Lj, dt in ex.map(launch_spec, RUN_SPEC))

    # Build control lookup tables
    ctrl_data = {}
    ctrl_bench = {}
    for spec in RUN_SPEC:
        rid, pi_tgt, th_j, v_j, hr, chi, t_end, _, save_ts = spec
        if pi_tgt > 0.0:
            continue
        out_csv = os.path.join(TMP, f"rotgrid_{rid}.csv")
        if save_ts:
            shutil.copy2(out_csv, os.path.join(HERE, f"ts_{rid}.csv"))
        rows = read_diag(out_csv)
        key = (hr, "cool01" if chi < 0.2 else ("cool05" if chi < 1.0 else "ad"))
        t_arr = np.array([r["t"] for r in rows])
        ctrl_data[key] = {
            "t": t_arr,
            "r0_full": np.array([r["Mdot_in_r0"] for r in rows]),
            "3r0_full": np.array([r["Mdot_in_3r0"] for r in rows]),
            "r0_gt15": np.array([r["Mdot_in_r0_gt15"] for r in rows]),
            "r0_gt30": np.array([r["Mdot_in_r0_gt30"] for r in rows]),
            "r0_gt45": np.array([r["Mdot_in_r0_gt45"] for r in rows]),
            "3r0_gt15": np.array([r["Mdot_in_3r0_gt15"] for r in rows]),
            "3r0_gt30": np.array([r["Mdot_in_3r0_gt30"] for r in rows]),
            "3r0_gt45": np.array([r["Mdot_in_3r0_gt45"] for r in rows]),
        }
        # Summarize disk equilibrium maintenance at t=0, 6, 12, 20, 40
        def at_t(t_val, col):
            return float(np.interp(t_val, t_arr, [r[col] for r in rows]))
        ctrl_bench[rid] = {
            "hr": hr, "chi_cool": "inf" if chi > 1e5 else chi,
            "Mdot_r0_t0": round(at_t(0, "Mdot_in_r0"), 4),
            "Mdot_r0_t12": round(at_t(12, "Mdot_in_r0"), 4),
            "Mdot_r0_t20": round(at_t(20, "Mdot_in_r0"), 4),
            "Mdot_r0_t40": round(at_t(40, "Mdot_in_r0"), 4),
            "rho_eq_r0_t0": round(at_t(0, "rho_eq_r0"), 4),
            "rho_eq_r0_t12": round(at_t(12, "rho_eq_r0"), 4),
            "rho_eq_r0_t20": round(at_t(20, "rho_eq_r0"), 4),
            "rho_eq_r0_t40": round(at_t(40, "rho_eq_r0"), 4),
            "rho_45_r0_t0": round(at_t(0, "rho_45_r0"), 4),
            "rho_45_r0_t20": round(at_t(20, "rho_45_r0"), 4),
            "rho_eq_over_45_t0": round(at_t(0, "rho_eq_r0") / max(at_t(0, "rho_45_r0"), 1e-9), 2),
            "rho_eq_over_45_t20": round(at_t(20, "rho_eq_r0") / max(at_t(20, "rho_45_r0"), 1e-9), 2),
            "cone_frac_r0_gt15_12_20": round(1.0 - float(np.mean(ctrl_data[key]["r0_gt15"][(t_arr >= 12) & (t_arr <= 20)])) / float(np.mean(ctrl_data[key]["r0_full"][(t_arr >= 12) & (t_arr <= 20)])), 4),
            "cone_frac_r0_gt30_12_20": round(1.0 - float(np.mean(ctrl_data[key]["r0_gt30"][(t_arr >= 12) & (t_arr <= 20)])) / float(np.mean(ctrl_data[key]["r0_full"][(t_arr >= 12) & (t_arr <= 20)])), 4),
            "cone_frac_r0_gt45_12_20": round(1.0 - float(np.mean(ctrl_data[key]["r0_gt45"][(t_arr >= 12) & (t_arr <= 20)])) / float(np.mean(ctrl_data[key]["r0_full"][(t_arr >= 12) & (t_arr <= 20)])), 4),
        }

    if not args.skip_benchmarks:
        bench["rotating_disk_equilibrium_controls"] = ctrl_bench
        with open(os.path.join(HERE, "hydro_benchmarks.json"), "w") as f:
            json.dump(bench, f, indent=2)

    # Summarize all 38 runs across multiple explicit time windows
    summary = []
    for spec in RUN_SPEC:
        rid, pi_tgt, th_j, v_j, hr, chi, t_end, _, save_ts = spec
        L_j, dt_run = run_results[rid]
        out_csv = os.path.join(TMP, f"rotgrid_{rid}.csv")
        if save_ts and pi_tgt > 0.0:
            shutil.copy2(out_csv, os.path.join(HERE, f"ts_{rid}.csv"))
        rows = read_diag(out_csv)
        key = (hr, "cool01" if chi < 0.2 else ("cool05" if chi < 1.0 else "ad"))
        c = ctrl_data[key]
        tag = f"gt{int(round(th_j))}"

        Mdot0_init, Pdot0, n_exp = disk_inflow_Pdot0(hr, v_in_frac=v_in_frac, beta=beta, delta_p=delta_p, r_in=r_in)
        Pi_j = (L_j / v_j) / Pdot0 if L_j > 0.0 else 0.0
        Lambda_E = 2.0 * Pi_j * (v_j / v_in_frac) if L_j > 0.0 else 0.0
        A_tot = 4.0 * math.pi * (r_in ** 2) * (1.0 - math.cos(math.radians(th_j)))
        rho_j_over_p = (L_j / (A_tot * 0.5 * v_j ** 3)) / delta_p if L_j > 0.0 else 0.0

        brk = [r["t"] for r in rows if r["broken_out"] >= 0.5]
        t_brk = brk[0] if brk else -1.0
        th_c_tr = max(r["theta_c_tr_deg"] for r in rows)
        E_max = max(r["E_cocoon"] for r in rows)

        if L_j <= 0.0:
            f_2_6 = f_6_12 = f_12_20 = f_6_20 = f_full_12_20 = f3_12_20 = 1.0
            s_12_20 = s_6_20 = 0.0
            f_20_30 = f_30_40 = f_20_40 = 1.0
            s_20_40 = 0.0
            noz_r0 = 0.0
        else:
            f_2_6, _ = win_stats(rows, c["t"], c["r0_" + tag], "Mdot_in_r0_gt_thj", 2.0, 6.0)
            f_6_12, _ = win_stats(rows, c["t"], c["r0_" + tag], "Mdot_in_r0_gt_thj", 6.0, 12.0)
            f_12_20, s_12_20 = win_stats(rows, c["t"], c["r0_" + tag], "Mdot_in_r0_gt_thj", 12.0, 20.0)
            f_6_20, s_6_20 = win_stats(rows, c["t"], c["r0_" + tag], "Mdot_in_r0_gt_thj", 6.0, 20.0)
            f_full_12_20, _ = win_stats(rows, c["t"], c["r0_full"], "Mdot_in_r0", 12.0, 20.0)
            f3_12_20, _ = win_stats(rows, c["t"], c["3r0_" + tag], "Mdot_in_3r0_gt_thj", 12.0, 20.0)
            if t_end >= 39.0:
                f_20_30, _ = win_stats(rows, c["t"], c["r0_" + tag], "Mdot_in_r0_gt_thj", 20.0, 30.0)
                f_30_40, _ = win_stats(rows, c["t"], c["r0_" + tag], "Mdot_in_r0_gt_thj", 30.0, 40.0)
                f_20_40, s_20_40 = win_stats(rows, c["t"], c["r0_" + tag], "Mdot_in_r0_gt_thj", 20.0, 40.0)
            else:
                f_20_30 = f_30_40 = f_20_40 = s_20_40 = -1.0
            msk = (c["t"] >= 12.0) & (c["t"] <= 20.0)
            noz_r0 = 1.0 - float(np.mean(c["r0_" + tag][msk])) / float(np.mean(c["r0_full"][msk]))

        sub12_20 = [r for r in rows if 12.0 <= r["t"] <= 20.0 + 1e-9]
        md0_12_20 = float(np.mean([r["Mdot_in_r0_gt_thj"] for r in sub12_20]))
        md3_12_20 = float(np.mean([r["Mdot_in_3r0_gt_thj"] for r in sub12_20]))
        summary.append({
            "run_id": rid, "nr": nr, "nt": nt, "r_in": r_in, "r_out": r_out,
            "L_j": L_j, "theta_j_deg": th_j, "v_j": v_j, "v_j_over_v_in": round(v_j / v_in_frac, 1),
            "hr": hr, "n_disk": round(n_exp, 2), "beta": beta, "delta_p": delta_p,
            "chi_cool": "inf" if chi > 1e5 else chi, "v_in_frac": v_in_frac, "t_end": t_end,
            "Pi_j": round(Pi_j, 2), "Lambda_E": round(Lambda_E, 1),
            "rho_j_over_polar": round(rho_j_over_p, 4),
            "t_break": round(t_brk, 3), "broken_out": int(t_brk > 0),
            "theta_c_tr_max_deg": round(th_c_tr, 1), "E_coc_max": round(E_max, 2),
            "Mdot_r0_same_12_20": round(md0_12_20, 4), "Mdot_3r0_same_12_20": round(md3_12_20, 4),
            "f_same_r0_2_6": round(f_2_6, 4),
            "f_same_r0_6_12": round(f_6_12, 4),
            "f_same_r0_12_20": round(f_12_20, 4), "std_same_r0_12_20": round(s_12_20, 4),
            "f_same_r0_6_20": round(f_6_20, 4), "std_same_r0_6_20": round(s_6_20, 4),
            "f_full_r0_12_20": round(f_full_12_20, 4),
            "f_same_3r0_12_20": round(f3_12_20, 4),
            "f_same_r0_20_30": round(f_20_30, 4),
            "f_same_r0_30_40": round(f_30_40, 4),
            "f_same_r0_20_40": round(f_20_40, 4), "std_same_r0_20_40": round(s_20_40, 4),
            "off_nozzle_frac_r0": round(noz_r0, 4),
            "rho_eq_r0_end": round(rows[-1]["rho_eq_r0"], 4),
            "rho_45_r0_end": round(rows[-1]["rho_45_r0"], 4),
            "rho_pole_r0_end": round(rows[-1]["rho_pole_r0"], 4),
            "runtime_s": round(dt_run, 1),
        })
        extra = f" | [20,30]={f_20_30:.3f} [30,40]={f_30_40:.3f}" if t_end >= 39.0 else ""
        print(f"  SUM [{rid:26s}] Pi={Pi_j:6.1f} r/p={rho_j_over_p:5.2f} "
              f"[2,6]={f_2_6:.3f} [6,12]={f_6_12:.3f} [12,20]={f_12_20:.3f}{extra}", flush=True)

    with open(os.path.join(HERE, "hydro_grid_summary.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(summary[0].keys()))
        w.writeheader()
        w.writerows(summary)

    # Resolution convergence (96x48 -> 128x64) + outer-boundary sensitivity (r_out = 50, 118x48 to t=40)
    if not args.skip_conv:
        print("Running resolution convergence (128x64) and r_out=50 checks ...", flush=True)
        Lj_h = Lj_from_Pi(69.7, 12.5, 0.25, v_in_frac)
        Lj_l = Lj_from_Pi(69.7, 25.0, 0.25, v_in_frac)
        Lj_r50 = Lj_from_Pi(203.2, 12.5, 0.25, v_in_frac)
        conv_jobs = [
            ("conv_off_128x64",
             [BIN, "--mode", "jet", "--nr", "128", "--nt", "64", "--r_in", "1.0", "--r_out", "25.0",
              "--gam", "1.6666667", "--theta_j", "30.0", "--L_j", "0.0", "--v_j", "12.5", "--M_j", "10.0",
              "--beta", "1.5", "--hr", "0.25", "--delta_p", "0.1", "--chi_cool", "1e9", "--T_eq_fac", "1.0",
              "--v_in_frac", "0.25", "--t_end", "20.0", "--cfl", "0.45",
              "--out", os.path.join(TMP, "conv_off_128x64.csv"), "--n_diag", "80"]),
            ("conv_v12p5_128x64",
             [BIN, "--mode", "jet", "--nr", "128", "--nt", "64", "--r_in", "1.0", "--r_out", "25.0",
              "--gam", "1.6666667", "--theta_j", "30.0", "--L_j", str(Lj_h), "--v_j", "12.5", "--M_j", "10.0",
              "--beta", "1.5", "--hr", "0.25", "--delta_p", "0.1", "--chi_cool", "1e9", "--T_eq_fac", "1.0",
              "--v_in_frac", "0.25", "--t_end", "20.0", "--cfl", "0.45",
              "--out", os.path.join(TMP, "conv_v12p5_128x64.csv"),
              "--snap", os.path.join(HERE, "snap_trans_128x64.csv"), "--n_diag", "80"]),
            ("conv_v25_128x64",
             [BIN, "--mode", "jet", "--nr", "128", "--nt", "64", "--r_in", "1.0", "--r_out", "25.0",
              "--gam", "1.6666667", "--theta_j", "30.0", "--L_j", str(Lj_l), "--v_j", "25.0", "--M_j", "10.0",
              "--beta", "1.5", "--hr", "0.25", "--delta_p", "0.1", "--chi_cool", "1e9", "--T_eq_fac", "1.0",
              "--v_in_frac", "0.25", "--t_end", "12.0", "--cfl", "0.45",
              "--out", os.path.join(TMP, "conv_v25_128x64.csv"), "--n_diag", "48"]),
            ("rout50_v12p5_Pi203_t45",
             [BIN, "--mode", "jet", "--nr", "118", "--nt", "48", "--r_in", "1.0", "--r_out", "50.0",
              "--gam", "1.6666667", "--theta_j", "45.0", "--L_j", str(Lj_r50), "--v_j", "12.5", "--M_j", "10.0",
              "--beta", "1.5", "--hr", "0.25", "--delta_p", "0.1", "--chi_cool", "1e9", "--T_eq_fac", "1.0",
              "--v_in_frac", "0.25", "--t_end", "40.0", "--cfl", "0.45",
              "--out", os.path.join(TMP, "rout50_v12p5_Pi203_t45.csv"), "--n_diag", "160"]),
        ]
        def run_cj(item):
            name, cmd = item
            outp = cmd[cmd.index("--out") + 1]
            if args.skip_existing and os.path.exists(outp):
                return name, 0.0
            dt = run_cmd(cmd)
            print(f"  conv [{name:24s}] done in {dt:.1f}s", flush=True)
            return name, dt
        with ThreadPoolExecutor(max_workers=2) as ex:
            cdts = dict(ex.map(run_cj, conv_jobs))

        # Assemble convergence CSV
        off96 = read_diag(os.path.join(TMP, "rotgrid_off_hr025.csv"))
        off128 = read_diag(os.path.join(TMP, "conv_off_128x64.csv"))
        t96, o96_30, o96_45 = np.array([r["t"] for r in off96]), np.array([r["Mdot_in_r0_gt30"] for r in off96]), np.array([r["Mdot_in_r0_gt45"] for r in off96])
        t128, o128_30 = np.array([r["t"] for r in off128]), np.array([r["Mdot_in_r0_gt30"] for r in off128])

        conv_rows = []
        def add_conv(case, grid, cells_th, r_out_v, t_end_v, rows, ct, co, dt_r):
            f26, _ = win_stats(rows, ct, co, "Mdot_in_r0_gt_thj", 2.0, 6.0)
            f612, _ = win_stats(rows, ct, co, "Mdot_in_r0_gt_thj", 6.0, 12.0)
            f1220, _ = win_stats(rows, ct, co, "Mdot_in_r0_gt_thj", 12.0, 20.0) if t_end_v >= 19.0 else (-1.0, -1.0)
            f3040, _ = win_stats(rows, ct, co, "Mdot_in_r0_gt_thj", 30.0, 40.0) if t_end_v >= 39.0 else (-1.0, -1.0)
            brk = [r["t"] for r in rows if r["broken_out"] >= 0.5]
            conv_rows.append({
                "case": case, "grid": grid, "r_out": r_out_v, "cells_across_theta_j": cells_th, "t_end": t_end_v,
                "t_break": round(brk[0] if brk else -1.0, 3),
                "f_same_r0_2_6": round(f26, 4), "f_same_r0_6_12": round(f612, 4),
                "f_same_r0_12_20": round(f1220, 4), "f_same_r0_30_40": round(f3040, 4),
                "E_coc_max": round(max(r["E_cocoon"] for r in rows), 2),
                "runtime_s": round(dt_r, 1),
            })

        add_conv("v12p5_Pi69p7_t30_hr25", "96x48", 16.0, 25.0, 20.0, read_diag(os.path.join(TMP, "rotgrid_v12p5_Pi69p7_t30_hr25.csv")), t96, o96_30, 0.0)
        add_conv("v12p5_Pi69p7_t30_hr25", "128x64", 21.3, 25.0, 20.0, read_diag(os.path.join(TMP, "conv_v12p5_128x64.csv")), t128, o128_30, cdts["conv_v12p5_128x64"])
        add_conv("v25_Pi69p7_t30_hr25", "96x48", 16.0, 25.0, 12.0, read_diag(os.path.join(TMP, "rotgrid_v25_Pi69p7_t30_hr25.csv")), t96, o96_30, 0.0)
        add_conv("v25_Pi69p7_t30_hr25", "128x64", 21.3, 25.0, 12.0, read_diag(os.path.join(TMP, "conv_v25_128x64.csv")), t128, o128_30, cdts["conv_v25_128x64"])
        add_conv("v12p5_Pi203p2_t45_hr25_rout", "96x48", 24.0, 25.0, 40.0, read_diag(os.path.join(TMP, "rotgrid_v12p5_Pi203p2_t45_hr25.csv")), t96, o96_45, 0.0)
        add_conv("v12p5_Pi203p2_t45_hr25_rout", "118x48", 24.0, 50.0, 40.0, read_diag(os.path.join(TMP, "rout50_v12p5_Pi203_t45.csv")), t96, o96_45, cdts["rout50_v12p5_Pi203_t45"])

        # Add relative differences against each pair's reference
        for k in range(0, len(conv_rows), 2):
            a, b = conv_rows[k], conv_rows[k + 1]
            for r in (a, b):
                r["rel_diff_f12_20_vs_ref"] = round(abs(r["f_same_r0_12_20"] - b["f_same_r0_12_20"]) / max(b["f_same_r0_12_20"], 1e-9), 4) if b["f_same_r0_12_20"] > 0 else -1.0
                r["rel_diff_f6_12_vs_ref"] = round(abs(r["f_same_r0_6_12"] - b["f_same_r0_6_12"]) / max(b["f_same_r0_6_12"], 1e-9), 4)
                r["rel_diff_E_coc_vs_ref"] = round(abs(r["E_coc_max"] - b["E_coc_max"]) / max(b["E_coc_max"], 1e-9), 4)

        with open(os.path.join(HERE, "hydro_convergence.csv"), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(conv_rows[0].keys()))
            w.writeheader()
            w.writerows(conv_rows)

    print(f"ALL HYDRO DONE in {(time.time() - t_start)/60.0:.2f} min.", flush=True)


if __name__ == "__main__":
    main()
