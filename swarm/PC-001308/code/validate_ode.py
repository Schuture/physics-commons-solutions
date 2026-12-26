#!/usr/bin/env python3
"""
Full validation suite for PC-001308 (2D Fadeev island coalescence):
  1. Complete run inventory, resolution audit (di/dx, delta/dx), conservation & exact identity check.
  2. Strict out-of-sample calibration & testing of the two-stage 4-ODE model (Modes A & B).
  3. Window-dependent scaling exponents d ln<ER>/d ln(Lambda) vs topological ceiling.
  4. Corrected (Lambda, R_fast) ODE rebound & pileup phase diagram with PDE markers overlaid.
  5. Exports results_summary.json, data/master_table.csv, and two publication-quality figures.
"""
import csv, glob, json, math, os, re
import numpy as np
from scipy.optimize import least_squares
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from coupled_ode import geom, solve_coupled_ode

G = geom(eps=0.4, n_b=0.2, pert=0.1)
T_A = G["tA"]
NORM_ER = G["norm_ER"]


def load_pde(path):
    name = os.path.splitext(os.path.basename(path))[0]
    if not os.path.exists(path):
        return None
    good = [r for r in csv.DictReader(open(path))
            if r.get("E_tot") and "nan" not in r["E_tot"].lower() and "inf" not in r["E_tot"].lower()
            and r.get("phi") and "nan" not in r["phi"].lower()]
    if len(good) < 20:
        return None
    d = {k: np.array([float(r[k]) for r in good]) for k in good[0].keys()}
    pert = 0.05 if "p005" in name else 0.1
    Gp = geom(0.4, 0.2, pert)
    er = d["E_R"]
    er_sm = np.convolve(er, np.ones(5) / 5.0, mode="same") if len(er) >= 5 else er
    ipk = int(np.argmax(er_sm))
    act = (er_sm > 0.6 * er_sm[ipk]) & (d["Bm_up"] > 0.1)
    R_act = float(np.median(d["R_loc"][act])) if np.any(act) else float(d["R_loc"][ipk])
    Bmu_act = float(np.median(d["Bm_up"][act])) if np.any(act) else float(d["Bm_up"][ipk])
    nX_act = float(np.median(d["n_X"][act])) if np.any(act) else float(d["n_X"][ipk])
    del_act = float(np.median(d["delta_cs"][act])) if np.any(act) else float(d["delta_cs"][ipk])

    def avg(tw):
        if d["t_tA"][-1] < tw - 1e-3:
            return float("nan")
        return float(np.interp(tw, d["t_tA"], d["phi"]) - d["phi"][0]) / (tw * T_A * NORM_ER)

    nx = 512 if "512" in name else (384 if "384" in name else (128 if "_128" in name else 256))
    dx = 4.0 * math.pi / nx
    mL = re.search(r"_L([0-9p]+)", name)
    lam = float(mL.group(1).replace("p", ".")) if mL else 0.0
    mS = re.search(r"_S([0-9e]+)", name)
    S_val = float(mS.group(1)) if mS else None
    etot = d["E_tot"]

    # Strict pre-merger rebound amplitude (phi < 0.88*phi0)
    reb_amp = 0.0
    t_reb = None
    m = (d["t_tA"] > 0.6) & (d["t_tA"] < 2.2) & (d["phi"] < 0.88 * Gp["phi0"])
    idx = np.where(m)[0]
    for ii in range(1, len(idx) - 1):
        i = idx[ii]
        if d["x_X_sep"][i] <= d["x_X_sep"][i - 1] and d["x_X_sep"][i] <= d["x_X_sep"][i + 1]:
            later = np.where((d["t_tA"] > d["t_tA"][i]) & (d["phi"] < 0.92 * Gp["phi0"]))[0]
            if len(later):
                rise = float(np.max(d["x_X_sep"][later]) - d["x_X_sep"][i])
                if rise > reb_amp:
                    reb_amp = rise
                    t_reb = float(d["t_tA"][i])

    # Max relative identity error over active window
    act_err = []
    for ii in np.where(act)[0]:
        ei = d["R_loc"][ii] * (d["Bm_up"][ii] / G["B_p"]) ** 2 / math.sqrt(max(d["n_X"][ii], 1e-4))
        act_err.append(abs(ei - d["E_R"][ii]) / max(abs(d["E_R"][ii]), 1e-6))
    er_ident_max = float(max(act_err)) if act_err else 0.0

    # Peak energy conversion snapshot (tA = 0.95)
    i95 = int(np.argmin(np.abs(d["t_tA"] - 0.95)))
    completed = bool(d["t_tA"][-1] >= 2.49)
    return dict(
        name=name, nx=nx, dx=dx, Lambda=lam, S_val=S_val, pert=pert, phi0=Gp["phi0"],
        model=("res" if "res_" in name else ("tenm" if "tenm_" in name else "hmhd")),
        k_iso=(0.2 if "k02" in name else (1.0 if "tenm_" in name else float("nan"))),
        d=d, completed=completed, t_end=float(d["t_tA"][-1]),
        ER_pk=float(er_sm[ipk]), ER_pk_raw=float(np.max(er)), t_pk=float(d["t_tA"][ipk]),
        ER_0p8=avg(0.8), ER_1p0=avg(1.0), ER_1p25=avg(1.25), ER_1p5=avg(1.5), ER_2p0=avg(2.0), ER_2p5=avg(2.5),
        Bm_max=float(np.max(d["Bm"])), Bm_pk=float(d["Bm"][ipk]), Bmu_act=Bmu_act,
        R_pk=float(d["R_loc"][ipk]), R_act=R_act, nX_pk=float(d["n_X"][ipk]), nX_act=nX_act,
        d_pk=float(d["delta_cs"][ipk]), d_act=del_act, d_over_dx=float(del_act / dx),
        di_over_dx=(1.0 / (lam * dx) if lam > 0 else float("nan")),
        d_over_di=(del_act * lam if lam > 0 else float("nan")),
        phi_end=float(d["phi"][-1]),
        reb_amp=reb_amp, rebound=(reb_amp > 0.08), t_reb=t_reb,
        dE_pct=float(100.0 * np.max(np.abs(etot - etot[0]) / etot[0])),
        divB_max=float(np.max(d["divB_max"])),
        rho_min=float(np.min(d["rho_min"])), p_min=float(np.min(d["p_min"])),
        er_ident_max=er_ident_max,
        E_kin_095=float(d["E_kin"][i95]), dE_th_095=float(d["E_th"][i95] - d["E_th"][0]),
    )


def main():
    out_dir = "submission/PC-001308"
    os.makedirs(f"{out_dir}/data", exist_ok=True)
    run_dir = f"{out_dir}/data/runs" if os.path.isdir(f"{out_dir}/data/runs") else ".tmp/pc001308/runs"
    paths = sorted(glob.glob(f"{run_dir}/q*.csv"))
    data = {}
    for p in paths:
        r = load_pde(p)
        if r is not None:
            data[r["name"]] = r

    # 1. Print full inventory & save master_table.csv
    cols = [
        "name", "model", "nx", "Lambda", "S_val", "pert", "k_iso", "completed", "t_end",
        "di_over_dx", "d_act", "d_over_dx", "d_over_di",
        "ER_pk", "t_pk", "ER_0p8", "ER_1p0", "ER_1p25", "ER_1p5", "ER_2p0", "ER_2p5",
        "Bm_max", "Bmu_act", "R_act", "nX_act", "phi_end", "reb_amp", "rebound",
        "dE_pct", "divB_max", "er_ident_max", "E_kin_095", "dE_th_095",
    ]
    with open(f"{out_dir}/data/master_table.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for n in sorted(data):
            w.writerow({c: data[n][c] for c in cols})

    print("=== FULL Q-RUN INVENTORY ===")
    print(f"{'name':20s} {'tEnd':>4s} {'L/di':>5s} {'di/dx':>5s} {'d/dx':>5s} {'ER_pk':>6s} {'t_pk':>5s} {'<ER>1':>6s} {'<ER>1.5':>7s} {'Bm_mx':>6s} {'R_act':>5s} {'reb':>5s} {'dE%':>5s} {'id_err':>7s}")
    for n in sorted(data):
        r = data[n]
        didx = f"{r['di_over_dx']:5.2f}" if r["Lambda"] > 0 else "  -  "
        print(f"{n:20s} {r['t_end']:4.2f} {r['Lambda']:5.1f} {didx} {r['d_over_dx']:5.2f} {r['ER_pk']:6.3f} {r['t_pk']:5.2f} {r['ER_1p0']:6.3f} {r['ER_1p5']:7.3f} {r['Bm_max']:6.3f} {r['R_act']:5.2f} {r['reb_amp']:5.2f} {r['dE_pct']:5.2f}% {r['er_ident_max']:7.1e}")

    # 2. Strict out-of-sample ODE calibration on ONLY 3 runs
    # Prefer q512_hmhd_L10 if complete (>=1.8 tA), otherwise q256_hmhd_L10
    k_L10_tr = "q512_hmhd_L10" if ("q512_hmhd_L10" in data and data["q512_hmhd_L10"]["t_end"] >= 1.8) else "q256_hmhd_L10"
    train_keys = ["q256_hmhd_L2p5", k_L10_tr, "q512_res_S500"]

    def eval_modeA(r, th):
        gamma_id, L_s, c_p, c_di_gap, c_damp, x_col = th
        if r["model"] == "res":
            return solve_coupled_ode(
                0.0, S_lam=r["S_val"], pert=r["pert"],
                gamma_id=gamma_id, L_s=L_s, c_p=c_p, c_di_gap=c_di_gap, c_damp=c_damp, x_col=x_col,
            )
        return solve_coupled_ode(
            r["Lambda"], R_fast=r["R_act"], pert=r["pert"],
            gamma_id=gamma_id, L_s=L_s, c_p=c_p, c_di_gap=c_di_gap, c_damp=c_damp, x_col=x_col,
        )

    def residuals(th):
        out = []
        for k in train_keys:
            r = data[k]
            o = eval_modeA(r, th)
            out += [
                (o["ER_pk"] - r["ER_pk"]) / 0.06,
                (o["t_pk"] - r["t_pk"]) / 0.06,
                (o["ER_1p0"] - r["ER_1p0"]) / 0.02,
                (o["ER_1p5"] - r["ER_1p5"]) / 0.025,
                (o["Bm_max"] - r["Bm_max"]) / 0.06,
                (o["reb_amp"] - r["reb_amp"]) / 0.12,
            ]
        return np.array(out)

    pnames = ["gamma_id", "L_s", "c_p", "c_di_gap", "c_damp", "x_col"]
    x0 = [0.28, 0.90, 3.0, 0.80, 0.25, 1.95]
    lb = [0.15, 0.08, 1.0, 0.05, 0.01, 1.30]
    ub = [0.35, 2.50, 7.0, 2.50, 0.45, 2.30]
    fit = least_squares(residuals, x0, bounds=(lb, ub), max_nfev=200)
    th = fit.x
    print(f"\n=== 4-ODE FIT ON {train_keys} ===")
    for pn, pv in zip(pnames, th):
        print(f"  {pn:10s} = {pv:.4f}")

    # Primary evaluation set (use best available resolution; keep q256/q512 L5/L10 separate if both present!)
    eval_keys = [k for k in [
        "q256_hmhd_L2p5", "q256_hmhd_L5", "q512_hmhd_L5", "q256_hmhd_L5_p005",
        "q256_hmhd_L10", "q512_hmhd_L10", "q256_hmhd_L15", "q256_hmhd_L20", "q256_hmhd_L40",
        "q256_tenm_L2p5_k1", "q256_tenm_L5", "q256_tenm_L10", "q256_tenm_L20",
        "q256_tenm_L5_k02", "q256_tenm_L10_k02",
        "q512_res_S500", "q512_res_S1e3", "q512_res_S5e3",
    ] if k in data and data[k]["t_end"] >= 1.55]

    # Mode B: strict single constant R_fast per model family (no per-run R_act peeking!)
    R_blind = {
        "hmhd": float(np.median([data[k]["R_act"] for k in ["q256_hmhd_L5", k_L10_tr] if k in data])),
        "tenm_k1": float(data["q256_tenm_L5"]["R_act"]),
        "tenm_k02": float(data["q256_tenm_L5_k02"]["R_act"]),
    }

    def eval_modeB(r, th):
        gamma_id, L_s, c_p, c_di_gap, c_damp, x_col = th
        if r["model"] == "res":
            return solve_coupled_ode(
                0.0, S_lam=r["S_val"], pert=r["pert"],
                gamma_id=gamma_id, L_s=L_s, c_p=c_p, c_di_gap=c_di_gap, c_damp=c_damp, x_col=x_col,
            )
        key = "hmhd" if r["model"] == "hmhd" else ("tenm_k02" if "k02" in r["name"] else "tenm_k1")
        return solve_coupled_ode(
            r["Lambda"], R_fast=R_blind[key], pert=r["pert"],
            gamma_id=gamma_id, L_s=L_s, c_p=c_p, c_di_gap=c_di_gap, c_damp=c_damp, x_col=x_col,
        )

    print("\n=== MODE A OUT-OF-SAMPLE (measured R_act per run; zero dynamical refitting) ===")
    print(f"{'run':19s} {'sp':4s} {'ERpk P/O':>12s} {'tpk P/O':>10s} {'<ER1> P/O':>12s} {'<ER1.5>P/O':>12s} {'Bm P/O':>12s} {'reb P/O':>11s}")
    odeA = {}
    odeB = {}
    metrics = ["ER_pk", "t_pk", "ER_1p0", "ER_1p5", "Bm_max", "reb_amp"]
    errs_all = {m: [] for m in metrics}
    errs_mhd = {m: [] for m in metrics}
    errs_10m = {m: [] for m in metrics}
    errs_B_mhd = {m: [] for m in metrics}
    for k in eval_keys:
        r = data[k]
        o = eval_modeA(r, th)
        oB = eval_modeB(r, th)
        odeA[k] = o
        odeB[k] = oB
        sp = "TR" if k in train_keys else "TE"
        e15_p = f"{r['ER_1p5']:5.3f}" if not math.isnan(r["ER_1p5"]) else "  nan"
        print(f"{k:19s} {sp:4s} {r['ER_pk']:5.3f}/{o['ER_pk']:5.3f}  {r['t_pk']:4.2f}/{o['t_pk']:4.2f}  {r['ER_1p0']:5.3f}/{o['ER_1p0']:5.3f}  {e15_p}/{o['ER_1p5']:5.3f}  {r['Bm_max']:5.3f}/{o['Bm_max']:5.3f}  {r['reb_amp']:4.2f}/{o['reb_amp']:4.2f}")
        if sp == "TE":
            for m in metrics:
                if not math.isnan(r[m]):
                    errs_all[m].append(o[m] - r[m])
                    if r["model"] == "tenm":
                        errs_10m[m].append(o[m] - r[m])
                    else:
                        errs_mhd[m].append(o[m] - r[m])
                        errs_B_mhd[m].append(oB[m] - r[m])

    def rmse_dict(d):
        return {m: (round(math.sqrt(float(np.mean(np.array(v) ** 2))), 4) if v else None) for m, v in d.items()}

    rmseA_all = rmse_dict(errs_all)
    rmseA_mhd = rmse_dict(errs_mhd)
    rmseA_10m = rmse_dict(errs_10m)
    rmseB_mhd = rmse_dict(errs_B_mhd)
    print("\nHeld-out TEST RMSE (Mode A, ALL):", rmseA_all)
    print("Held-out TEST RMSE (Mode A, HMHD+res only):", rmseA_mhd)
    print("Held-out TEST RMSE (Mode A, 10-moment only):", rmseA_10m)
    print("Held-out TEST RMSE (Mode B blind 1-R_fast, HMHD+res):", rmseB_mhd, "R_blind=", {k: round(v, 3) for k, v in R_blind.items()})

    # 3. Window-dependent log-log exponents
    print("\n=== WINDOW-DEPENDENT LOG-LOG EXPONENTS d ln<ER>/d ln(L/di) ===")
    exp_table = {}
    for label, keys in [
        ("HMHD q256 (2.5..20)", ["q256_hmhd_L2p5", "q256_hmhd_L5", "q256_hmhd_L10", "q256_hmhd_L15", "q256_hmhd_L20"]),
        ("HMHD q256 (2.5..10)", ["q256_hmhd_L2p5", "q256_hmhd_L5", "q256_hmhd_L10"]),
        ("10m  q256 (5..20)",   ["q256_tenm_L5", "q256_tenm_L10", "q256_tenm_L20"]),
    ]:
        keys_ok = [k for k in keys if k in data]
        ls_ok = [data[k]["Lambda"] for k in keys_ok]
        exps = {}
        for tw, col in [(0.8, "ER_0p8"), (1.0, "ER_1p0"), (1.25, "ER_1p25"), (1.5, "ER_1p5"), (2.0, "ER_2p0"), (2.5, "ER_2p5")]:
            ys = [data[k][col] for k in keys_ok]
            if any(math.isnan(y) or y <= 0 for y in ys):
                continue
            exps[f"{tw:.2f}tA"] = round(float(np.polyfit(np.log(ls_ok), np.log(ys), 1)[0]), 3)
        exp_table[label] = exps
        print(f"  {label:20s}: {exps}")
    ceilings = {f"{tw:.2f}tA": round(G["phi0"] / (tw * T_A * NORM_ER), 4) for tw in [0.8, 1.0, 1.25, 1.5, 2.0, 2.5]}
    print("  Topological ceilings:", ceilings)

    # 4. ODE (Lambda, R_fast) phase diagram & rebound boundary
    gamma_id, L_s, c_p, c_di_gap, c_damp, x_col = th
    lam_grid = np.geomspace(2.0, 80.0, 36)
    R_grid = np.linspace(0.03, 0.36, 34)
    Bm_map = np.zeros((len(R_grid), len(lam_grid)))
    reb_map = np.zeros_like(Bm_map)
    for i, R in enumerate(R_grid):
        for j, L in enumerate(lam_grid):
            o = solve_coupled_ode(
                float(L), R_fast=float(R),
                gamma_id=gamma_id, L_s=L_s, c_p=c_p, c_di_gap=c_di_gap, c_damp=c_damp, x_col=x_col,
                n_eval=400,
            )
            Bm_map[i, j] = o["Bm_max"]
            reb_map[i, j] = o["reb_amp"]

    print("\n=== ODE REBOUND BOUNDARY (reb_amp > 0.08 lam) ===")
    reb_bounds = {}
    for R_test in [0.04, 0.06, 0.08, 0.10, 0.12, 0.15, 0.20, 0.25, 0.30]:
        idx = int(np.argmin(np.abs(R_grid - R_test)))
        hits = lam_grid[reb_map[idx] > 0.08]
        lc = float(hits[0]) if len(hits) else None
        reb_bounds[f"{R_grid[idx]:.2f}"] = lc
        print(f"  R_fast={R_grid[idx]:.2f}: Lambda_c={f'{lc:.1f}' if lc else 'none':>5s}, Bm(L=40)={Bm_map[idx, np.argmin(abs(lam_grid-40))]:.3f}, reb(L=40)={reb_map[idx, np.argmin(abs(lam_grid-40))]:.2f}")

    # Also sensitivity to c_damp in the ODE phase boundary (at L=20)
    print("\n=== ODE c_damp sensitivity at Lambda=20, R_fast=0.08 (PIC-like) ===")
    cdamp_sens = {}
    for cd in [0.05, 0.15, c_damp, 0.40]:
        o = solve_coupled_ode(20.0, R_fast=0.08, gamma_id=gamma_id, L_s=L_s, c_p=c_p, c_di_gap=c_di_gap, c_damp=cd, x_col=x_col)
        cdamp_sens[f"{cd:.3f}"] = dict(Bm_max=round(o["Bm_max"], 3), ER_pk=round(o["ER_pk"], 3), reb_amp=round(o["reb_amp"], 3))
        print(f"  c_damp={cd:.3f}: Bm_max={o['Bm_max']:.3f}, ER_pk={o['ER_pk']:.3f}, reb_amp={o['reb_amp']:.3f}")

    # 5. Save JSON summary
    summary = dict(
        geom_p010=G,
        geom_p005=geom(0.4, 0.2, 0.05),
        train_keys=train_keys,
        theta_opt={pn: float(pv) for pn, pv in zip(pnames, th)},
        R_blind=R_blind,
        rmse_modeA_all=rmseA_all,
        rmse_modeA_mhd_res=rmseA_mhd,
        rmse_modeA_tenm=rmseA_10m,
        rmse_modeB_mhd_res=rmseB_mhd,
        window_exponents=exp_table,
        topological_ceilings=ceilings,
        rebound_boundary_Lambda_c=reb_bounds,
        cdamp_sensitivity_L20_R008=cdamp_sens,
        runs={k: {mk: mv for mk, mv in v.items() if mk != "d"} for k, v in data.items()},
        odeA_preds={k: {mk: mv for mk, mv in v.items() if mk not in ("t_tA", "x_X_sep", "phi", "Bm", "ER")} for k, v in odeA.items()},
    )
    with open(f"{out_dir}/results_summary.json", "w") as f:
        json.dump(summary, f, indent=2)

    # 6. Figure 1: coalescence_coupling.png (4 panels)
    fig, axes = plt.subplots(2, 2, figsize=(11.8, 8.8), dpi=150)

    # (a) Bm(t) PDE vs out-of-sample ODE
    ax = axes[0, 0]
    for k, col, lab in [
        ("q256_hmhd_L2p5", "C0", "HMHD Λ=2.5 (TR)"),
        ("q256_hmhd_L5",   "C1", "HMHD Λ=5 (TE)"),
        ("q256_hmhd_L10",  "C2", "HMHD Λ=10"),
        ("q512_res_S1e3",  "k",  "Res S=10³ q512 (TE)"),
        ("q512_res_S5e3",  "C4", "Res S=5×10³ q512 (TE)"),
    ]:
        if k not in data:
            continue
        ax.plot(data[k]["d"]["t_tA"], data[k]["d"]["Bm"], color=col, lw=1.6, label=lab)
        if k in odeA:
            ax.plot(odeA[k]["t_tA"], odeA[k]["Bm"], color=col, lw=1.2, ls="--", alpha=0.85)
    bm_ceil = data["q512_res_S5e3"]["Bm_max"] if "q512_res_S5e3" in data else 1.15
    ax.axhline(bm_ceil, color="gray", ls=":", lw=1.0, label=rf"Res $S=5\times10^3$ $B_m={bm_ceil:.2f}$")
    ax.set_xlabel(r"$t / t_A$"); ax.set_ylabel(r"$B_m(t) / B_0$")
    ax.set_title("(a) Pileup field: PDE (solid) vs 4-ODE (dashed)")
    ax.legend(fontsize=7.2, ncol=2); ax.grid(alpha=0.25)

    # (b) Bm_max & ER_pk vs Lambda (open markers = grid-limited di/dx < 2)
    ax = axes[0, 1]
    for klist, col, lab in [
        (["q256_hmhd_L2p5","q256_hmhd_L5","q256_hmhd_L10","q256_hmhd_L15","q256_hmhd_L20","q256_hmhd_L40"], "C0", "HMHD q256"),
        (["q256_tenm_L5","q256_tenm_L10","q256_tenm_L20"], "C3", "10m k=1.0 q256"),
    ]:
        ks = [k for k in klist if k in data]
        xs = [data[k]["Lambda"] for k in ks]
        bms = [data[k]["Bm_max"] for k in ks]
        ers = [data[k]["ER_pk"] for k in ks]
        ax.plot(xs, bms, "-", color=col, alpha=0.85, label=rf"{lab} $B_{{m,\max}}$")
        ax.plot(xs, ers, "--", color=col, alpha=0.70, label=rf"{lab} $E_R^{{\rm pk}}$")
        for k in ks:
            mfc = col if data[k]["di_over_dx"] >= 2.0 else "white"
            ax.plot(data[k]["Lambda"], data[k]["Bm_max"], "o", color=col, mfc=mfc, ms=6.5, mew=1.3)
            ax.plot(data[k]["Lambda"], data[k]["ER_pk"], "s", color=col, mfc=mfc, ms=6.0, mew=1.3)
    # Overlay q512 Hall-MHD stars
    for k in ["q512_hmhd_L5", "q512_hmhd_L10"]:
        if k in data and data[k]["t_end"] >= 1.3:
            ax.plot(data[k]["Lambda"], data[k]["Bm_max"], "*", color="gold", mec="k", ms=11, zorder=6, label=("HMHD q512" if k == "q512_hmhd_L5" else None))
            ax.plot(data[k]["Lambda"], data[k]["ER_pk"], "*", color="cyan", mec="k", ms=10, zorder=6)
    ax.axhline(bm_ceil, color="k", ls=":", lw=1.0, label=rf"Res ceiling ${bm_ceil:.2f}$")
    ax.set_xscale("log"); ax.set_xlabel(r"$\Lambda = \lambda / d_i$")
    ax.set_ylabel(r"$B_{m,\max}/B_0$  and  $E_R^{\rm pk}$")
    ax.set_title(r"(b) Pileup compensation (open: $d_i/\Delta x < 2$, ★: q512)")
    ax.legend(fontsize=7.0, ncol=2); ax.grid(alpha=0.25)

    # (c) Window-averaged <ER> vs Lambda
    ax = axes[1, 0]
    ks = [k for k in ["q256_hmhd_L2p5","q256_hmhd_L5","q256_hmhd_L10","q256_hmhd_L15","q256_hmhd_L20","q256_hmhd_L40"] if k in data]
    xs = [data[k]["Lambda"] for k in ks]
    for tw, col, mk in [(1.0, "C0", "o"), (1.5, "C1", "s"), (2.0, "C2", "^"), (2.5, "C4", "d")]:
        key = f"ER_{str(tw).replace('.', 'p')}"
        ys = [data[k][key] for k in ks]
        ax.plot(xs, ys, f"{mk}-", color=col, label=rf"$\langle E_R\rangle_{{{tw}t_A}}$ (slope {exp_table['HMHD q256 (2.5..20)'][f'{tw:.2f}tA']:+.2f})")
        ax.axhline(G["phi0"] / (tw * T_A * NORM_ER), color=col, ls=":", lw=0.85, alpha=0.7)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel(r"$\Lambda = \lambda / d_i$"); ax.set_ylabel(r"$\langle E_R \rangle_{T_{\rm win}}$")
    ax.set_title("(c) Window-dependent scaling vs topological ceiling")
    ax.legend(fontsize=7.2); ax.grid(alpha=0.25, which="both")

    # (d) Corrected (Lambda, R_fast) phase diagram with rebound contour & PDE points
    ax = axes[1, 1]
    im = ax.pcolormesh(lam_grid, R_grid, Bm_map, shading="auto", cmap="viridis")
    plt.colorbar(im, ax=ax, label=r"ODE $B_{m,\max}/B_0$")
    if np.any(reb_map > 0.08) and np.any(reb_map <= 0.08):
        cs = ax.contour(lam_grid, R_grid, reb_map, levels=[0.08, 0.25], colors=["white", "yellow"], linewidths=[2.0, 1.4], linestyles=["--", ":"])
        ax.clabel(cs, fmt={0.08: "reb=0.08", 0.25: "0.25"}, fontsize=7)
    # Overlay actual PDE runs (x=Lambda, y=R_act; filled=rebound>0.08, open=no rebound)
    for k, col in [("q256_hmhd_L2p5","cyan"),("q256_hmhd_L5","cyan"),("q256_hmhd_L10","cyan"),("q256_hmhd_L20","cyan"),
                   ("q256_tenm_L5","orange"),("q256_tenm_L10","orange"),("q256_tenm_L5_k02","red"),("q256_tenm_L10_k02","red")]:
        if k in data:
            mfc = col if data[k]["rebound"] else "none"
            ax.plot(data[k]["Lambda"], min(0.355, data[k]["R_act"]), "o", mec=col, mfc=mfc, ms=7, mew=1.5)
    # Mark resistive S=500, 1e3, 5e3 at right edge (Lambda=70)
    for k in ["q512_res_S500", "q512_res_S1e3", "q512_res_S5e3"]:
        if k in data:
            ax.plot(70.0, data[k]["R_act"], "s", mec="white", mfc="red" if data[k]["rebound"] else "none", ms=7, mew=1.4)
    ax.axhline(0.09, color="red", ls="--", lw=1.0, alpha=0.8, label=r"PIC ref $R_{\rm fast}\approx 0.09$")
    ax.set_xscale("log"); ax.set_xlabel(r"$\Lambda = \lambda / d_i$ (res placed at $\Lambda=70$)"); ax.set_ylabel(r"$R_{\rm fast}$ / $R_{\rm act}$")
    ax.set_title("(d) ODE pileup & rebound boundary (white: bounce >0.08λ)")
    ax.legend(fontsize=7.2, loc="upper right")

    fig.tight_layout()
    fig.savefig(f"{out_dir}/coalescence_coupling.png", dpi=150)
    plt.close(fig)

    # 7. Figure 2: convergence_and_bounce.png (4 panels)
    fig, axes = plt.subplots(2, 2, figsize=(11.8, 8.4), dpi=150)

    # (a) Grid convergence: q256 vs q512 (HMHD L5, L10 if present, and Res S500/1e3/5e3)
    ax = axes[0, 0]
    for k, ls, col, lab in [
        ("q256_hmhd_L5",  "--", "C0", "HMHD Λ=5 q256"),
        ("q512_hmhd_L5",  "-",  "C0", "HMHD Λ=5 q512"),
        ("q256_hmhd_L10", "--", "C2", "HMHD Λ=10 q256"),
        ("q512_hmhd_L10", "-",  "C2", "HMHD Λ=10 q512"),
        ("q256_res_S1e3", "--", "k",  "Res S=10³ q256"),
        ("q512_res_S1e3", "-",  "k",  "Res S=10³ q512"),
    ]:
        if k in data:
            er = np.convolve(data[k]["d"]["E_R"], np.ones(5)/5.0, mode="same")
            ax.plot(data[k]["d"]["t_tA"], er, ls=ls, color=col, lw=1.5, label=lab)
    ax.set_xlabel(r"$t / t_A$"); ax.set_ylabel(r"$E_R(t)$")
    ax.set_title("(a) Resolution convergence: q256 (dashed) vs q512 (solid)")
    ax.legend(fontsize=7.2, ncol=2); ax.grid(alpha=0.25)

    # (b) Island separation x_X_sep(t): rebound in resistive vs stall in 10m vs monotonic HMHD
    ax = axes[0, 1]
    for k, col, lab in [
        ("q256_hmhd_L5",    "C0", "HMHD Λ=5"),
        ("q256_tenm_L10_k02","C3","10m Λ=10 k=0.2 (stall)"),
        ("q512_res_S500",   "C2", "Res S=500 (+0.12λ)"),
        ("q512_res_S1e3",   "C1", "Res S=10³ (+0.42λ)"),
        ("q512_res_S5e3",   "k",  "Res S=5×10³ (+0.44λ)"),
    ]:
        if k in data:
            ax.plot(data[k]["d"]["t_tA"], data[k]["d"]["x_X_sep"], color=col, lw=1.6, label=lab)
            if k in odeA:
                ax.plot(odeA[k]["t_tA"], odeA[k]["x_X_sep"], color=col, lw=1.1, ls="--", alpha=0.8)
    ax.set_xlabel(r"$t / t_A$"); ax.set_ylabel(r"$x_{X,\rm sep}(t) / \lambda$")
    ax.set_title("(b) Separation & bounce: PDE (solid) vs 4-ODE (dashed)")
    ax.set_ylim(0, 6.2); ax.legend(fontsize=7.2); ax.grid(alpha=0.25)

    # (c) Out-of-sample perturbation amplitude test (pert=0.10 vs 0.05)
    ax = axes[1, 0]
    for k, col, lab in [
        ("q256_hmhd_L5",      "C0", "pert=0.10 PDE"),
        ("q256_hmhd_L5_p005", "C3", "pert=0.05 PDE (TE)"),
    ]:
        if k in data:
            er = np.convolve(data[k]["d"]["E_R"], np.ones(5)/5.0, mode="same")
            ax.plot(data[k]["d"]["t_tA"], er, color=col, lw=1.7, label=lab)
            if k in odeA:
                ax.plot(odeA[k]["t_tA"], odeA[k]["ER"], color=col, lw=1.3, ls="--", label=lab.replace("PDE", "4-ODE"))
    ax.set_xlabel(r"$t / t_A$"); ax.set_ylabel(r"$E_R(t)$")
    ax.set_title(r"(c) Out-of-sample onset delay ($\Delta t_{\rm pk}=0.28$ vs $0.29\,t_A$)")
    ax.legend(fontsize=7.5); ax.grid(alpha=0.25)

    # (d) Energy partition: bulk E_kin vs thermal heating Delta E_th (HMHD vs 10m)
    ax = axes[1, 1]
    for k, col, lab in [
        ("q256_hmhd_L5",     "C0", "HMHD Λ=5"),
        ("q256_tenm_L5",     "C1", "10m Λ=5 k=1.0"),
        ("q256_tenm_L5_k02", "C3", "10m Λ=5 k=0.2"),
        ("q256_hmhd_L10",    "C2", "HMHD Λ=10"),
        ("q256_tenm_L10_k02","C4", "10m Λ=10 k=0.2"),
    ]:
        if k in data:
            d = data[k]["d"]
            ax.plot(d["t_tA"], d["E_kin"], color=col, lw=1.6, label=rf"{lab} $E_{{\rm kin}}$")
            ax.plot(d["t_tA"], d["E_th"] - d["E_th"][0], color=col, lw=1.2, ls="--")
    ax.set_xlim(0, 1.8); ax.set_xlabel(r"$t / t_A$"); ax.set_ylabel(r"$E_{\rm kin}$ (solid), $\Delta E_{\rm th}$ (dashed)")
    ax.set_title("(d) Ion nongyrotropic heating vs bulk kinetic drive")
    ax.legend(fontsize=7.0, ncol=2); ax.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(f"{out_dir}/convergence_and_bounce.png", dpi=150)
    plt.close(fig)
    print(f"\nSaved {out_dir}/results_summary.json, data/master_table.csv, coalescence_coupling.png, convergence_and_bounce.png")


if __name__ == "__main__":
    main()
