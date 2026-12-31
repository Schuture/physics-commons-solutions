#!/usr/bin/env python3
"""
Full validation suite for PC-001308 (2D Fadeev island coalescence):
  1. Complete run inventory, resolution audit (di/dx, delta/dx), convergence sequences,
     energy conservation, and exact algebraic identity check.
  2. Strict out-of-sample calibration & testing of the two-stage 4-ODE model under three
     explicitly distinguished closure modes:
       - Mode A    : measured local rate R_act supplied to ALL runs (Hall, 10m, and resistive).
       - Mode A-SP : measured R_act for Hall/10m; Sweet-Parker c_sp/sqrt(S*vAm) for resistive.
       - Mode B    : blind closure (training-only constant R_blind for Hall, reference-run
                     R_blind for 10m, Sweet-Parker for resistive; zero HMHD test leakage).
  3. Direct comparison against BOTH:
       - Ref-Base     : pert-blind simple reference (log-Lambda interpolation of Hall training
                        runs; copying the resistive training run), broken out explicitly on
                        fixed-pert (pert=0.10) subsets as well as clean3_best / hall_resolved_2.
       - Ref-LinShift : leakage-free amplitude-aware reference shifting the pert=0.10 training
                        trajectory by dt = -ln(pert/0.10)/(gamma_tr*tA) (with exact geometric
                        flux scaling phi0(pert)/phi0(0.10)), tested on 7 changed-amplitude runs
                        (pert in {0.02, 0.05, 0.20} across HMHD Lambda=2.5, 5 and Res S=500).
  4. Window-dependent scaling exponents d ln<ER>/d ln(Lambda) vs topological ceilings.
  5. (Lambda, R_fast) ODE rebound & pileup phase diagram, c_damp sensitivity, and training-set
     identifiability check.
  6. Exports results_summary.json, data/master_table.csv, and three publication-quality figures.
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
METRICS = ["ER_pk", "t_pk", "ER_1p0", "ER_1p5", "Bm_max", "reb_amp"]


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
    mp = re.search(r"_p(\d+)", name)
    pert = float(mp.group(1)[0] + "." + mp.group(1)[1:]) if mp else 0.1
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

    nx = (1024 if "1024" in name else
          768 if "768" in name else
          512 if "512" in name else
          384 if "384" in name else
          128 if "_128" in name else 256)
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

    # Peak energy conversion snapshot (tA = 0.95) & pre-merger collision energetics
    i95 = int(np.argmin(np.abs(d["t_tA"] - 0.95)))
    pre = d["phi"] < 0.85 * Gp["phi0"]
    E_kin_pre_pk = float(np.max(d["E_kin"][pre])) if np.any(pre) else float(np.max(d["E_kin"]))
    vx_app = -np.gradient(0.5 * d["x_X_sep"], d["t"])
    v_app_pk = float(np.max(vx_app[pre])) if np.any(pre) else float(np.max(vx_app))
    E_mag_0 = float(d["E_mag"][0])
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
        E_mag_0=E_mag_0, E_kin_pre_pk=E_kin_pre_pk, v_app_pk=v_app_pk,
    )


def eval_ode_mode(r, th, res_mode="measured", R_override=None):
    """Evaluate 4-ODE for run r under explicit closure mode.
    res_mode='measured': supplies R_fast=r['R_act'] to resistive runs too (true Mode A).
    res_mode='sp':       passes R_fast=None for resistive runs (Sweet-Parker closure).
    """
    gamma_id, L_s, c_p, c_di_gap, c_damp, x_col = th
    if r["model"] == "res":
        rf = (r["R_act"] if R_override is None else R_override) if res_mode == "measured" else None
        return solve_coupled_ode(
            0.0, R_fast=rf, S_lam=r["S_val"], pert=r["pert"],
            gamma_id=gamma_id, L_s=L_s, c_p=c_p, c_di_gap=c_di_gap, c_damp=c_damp, x_col=x_col,
        )
    rf = r["R_act"] if R_override is None else R_override
    return solve_coupled_ode(
        r["Lambda"], R_fast=rf, pert=r["pert"],
        gamma_id=gamma_id, L_s=L_s, c_p=c_p, c_di_gap=c_di_gap, c_damp=c_damp, x_col=x_col,
    )


def fit_ode(data, train_keys, res_mode="measured"):
    pnames = ["gamma_id", "L_s", "c_p", "c_di_gap", "c_damp", "x_col"]
    x0 = [0.28, 0.90, 3.0, 0.80, 0.25, 1.95]
    lb = [0.15, 0.08, 1.0, 0.05, 0.01, 1.30]
    ub = [0.35, 2.50, 7.0, 2.50, 0.45, 2.30]

    def residuals(th):
        out = []
        for k in train_keys:
            r = data[k]
            o = eval_ode_mode(r, th, res_mode=res_mode)
            out += [
                (o["ER_pk"] - r["ER_pk"]) / 0.06,
                (o["t_pk"] - r["t_pk"]) / 0.06,
                (o["ER_1p0"] - r["ER_1p0"]) / 0.02,
                (o["ER_1p5"] - r["ER_1p5"]) / 0.025,
                (o["Bm_max"] - r["Bm_max"]) / 0.06,
                (o["reb_amp"] - r["reb_amp"]) / 0.12,
            ]
        return np.array(out)

    fit = least_squares(residuals, x0, bounds=(lb, ub), max_nfev=200)
    return fit.x, {pn: float(pv) for pn, pv in zip(pnames, fit.x)}


def compute_rmse(data, preds, keys):
    errs = {m: [] for m in METRICS}
    for k in keys:
        if k not in data or k not in preds:
            continue
        r = data[k]
        o = preds[k]
        for m in METRICS:
            if not math.isnan(r[m]) and not math.isnan(o[m]):
                errs[m].append(o[m] - r[m])
    return {m: (round(math.sqrt(float(np.mean(np.array(v) ** 2))), 4) if v else None) for m, v in errs.items()}


def simple_baseline_preds(data, hall_lo_key, hall_hi_key, res_key, target_keys):
    """Simple pert-blind reference baseline (Ref-Base): log-Lambda interpolation of two Hall
    training runs, and direct copy of the resistive training run."""
    r_lo = data[hall_lo_key]
    r_hi = data[hall_hi_key]
    r_res = data[res_key]
    ln_lo = math.log(r_lo["Lambda"])
    ln_hi = math.log(r_hi["Lambda"])
    preds = {}
    for k in target_keys:
        if k not in data:
            continue
        r = data[k]
        if r["model"] == "res":
            preds[k] = {m: float(r_res[m]) for m in METRICS}
        else:
            w = (math.log(r["Lambda"]) - ln_lo) / (ln_hi - ln_lo)
            preds[k] = {m: float((1.0 - w) * r_lo[m] + w * r_hi[m]) for m in METRICS}
    return preds


def measure_train_gamma(data, train_keys, t0, t1):
    """Measure mean exponential displacement growth rate d ln(pi - x_X_sep/2)/dt
    strictly on the pert=0.10 training runs over t/t_A in [t0, t1]."""
    gs = []
    for k in train_keys:
        r = data[k]
        t = r["d"]["t"]
        tA = r["d"]["t_tA"]
        disp = math.pi - 0.5 * r["d"]["x_X_sep"]
        m = (tA >= t0) & (tA <= t1) & (disp > 1e-6)
        gs.append(float(np.polyfit(t[m], np.log(disp[m]), 1)[0]))
    return float(np.mean(gs)), {k: round(g, 4) for k, g in zip(train_keys, gs)}


def linshift_baseline_preds(data, hall_lo_key, hall_hi_key, res_key, target_keys, gamma_tr, scale_phi=True):
    """Leakage-free amplitude-aware linear-shift reference (Ref-LinShift):
    reduces identically to Ref-Base at pert=0.10; for pert != 0.10, shifts the
    interpolated/copied pert=0.10 training trajectory by dt = -ln(pert/0.10)/(gamma_tr*tA)
    and rescales phi(t) by exact geometric phi0(pert)/phi0(0.10) when scale_phi=True.
    ER_pk, Bm_max, and reb_amp stay at their pert=0.10 reference values."""
    r_lo = data[hall_lo_key]
    r_hi = data[hall_hi_key]
    r_res = data[res_key]
    ln_lo = math.log(r_lo["Lambda"])
    ln_hi = math.log(r_hi["Lambda"])
    t_grid = np.linspace(0.0, 2.5, 501)
    phi_lo = np.interp(t_grid, r_lo["d"]["t_tA"], r_lo["d"]["phi"] - r_lo["d"]["phi"][0])
    phi_hi = np.interp(t_grid, r_hi["d"]["t_tA"], r_hi["d"]["phi"] - r_hi["d"]["phi"][0])
    phi_res = np.interp(t_grid, r_res["d"]["t_tA"], r_res["d"]["phi"] - r_res["d"]["phi"][0])
    phi0_010 = G["phi0"]
    preds = {}
    for k in target_keys:
        if k not in data:
            continue
        r = data[k]
        if r["model"] == "res":
            b = {m: float(r_res[m]) for m in METRICS}
            phi_base = phi_res
        else:
            w = (math.log(r["Lambda"]) - ln_lo) / (ln_hi - ln_lo)
            b = {m: float((1.0 - w) * r_lo[m] + w * r_hi[m]) for m in METRICS}
            phi_base = (1.0 - w) * phi_lo + w * phi_hi
        if abs(r["pert"] - 0.1) < 1e-9:
            preds[k] = b
            continue
        dt_tA = -math.log(r["pert"] / 0.10) / (gamma_tr * T_A)
        sf = (r["phi0"] / phi0_010) if scale_phi else 1.0
        out = dict(b)
        out["t_pk"] = float(b["t_pk"] + dt_tA)
        for tw, col in [(1.0, "ER_1p0"), (1.5, "ER_1p5")]:
            ts = tw - dt_tA
            ph = 0.0 if ts <= 0.0 else float(np.interp(ts, t_grid, phi_base)) * sf
            out[col] = float(ph / (tw * T_A * NORM_ER))
        preds[k] = out
    return preds


def main():
    base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    out_dir = base_dir
    os.makedirs(f"{out_dir}/data", exist_ok=True)
    run_dir = f"{out_dir}/data/runs"

    # Load all quarter-domain runs (q*.csv) and full-domain 128 reference runs
    data = {}
    for p in sorted(glob.glob(f"{run_dir}/q*.csv")):
        r = load_pde(p)
        if r is not None:
            data[r["name"]] = r
    ref_full = {}
    for p in sorted(glob.glob(f"{run_dir}/*.csv")):
        bn = os.path.basename(p)
        if not bn.startswith("q"):
            r = load_pde(p)
            if r is not None:
                ref_full[r["name"]] = r
    all_runs = {**data, **ref_full}

    # 1. Print full inventory & save master_table.csv (all q* runs)
    cols = [
        "name", "model", "nx", "Lambda", "S_val", "pert", "k_iso", "completed", "t_end",
        "di_over_dx", "d_act", "d_over_dx", "d_over_di",
        "ER_pk", "t_pk", "ER_0p8", "ER_1p0", "ER_1p25", "ER_1p5", "ER_2p0", "ER_2p5",
        "Bm_max", "Bmu_act", "R_act", "nX_act", "phi_end", "reb_amp", "rebound",
        "dE_pct", "divB_max", "er_ident_max", "E_kin_095", "dE_th_095",
        "E_mag_0", "E_kin_pre_pk", "v_app_pk",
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

    # Resolution convergence sequences
    conv_seqs = {
        "hmhd_L5": ["q_hmhd_L5_128", "q256_hmhd_L5", "q512_hmhd_L5"],
        "hmhd_L5_p005": ["q256_hmhd_L5_p005", "q512_hmhd_L5_p005"],
        "hmhd_L10": ["q256_hmhd_L10", "q512_hmhd_L10"],
        "res_S500": ["q256_res_S500", "q512_res_S500", "q768_res_S500"],
        "res_S500_p005": ["q512_res_S500_p005", "q768_res_S500_p005"],
        "res_S500_p020": ["q512_res_S500_p020", "q768_res_S500_p020"],
        "res_S1e3": ["res_S1e3_128", "q256_res_S1e3", "q512_res_S1e3", "q1024_res_S1e3"],
        "res_S5e3": ["res_S5e3_128", "q256_res_S5e3", "q512_res_S5e3"],
    }
    convergence_tables = {}
    print("\n=== RESOLUTION CONVERGENCE SEQUENCES ===")
    for label, seq in conv_seqs.items():
        rows = []
        for k in seq:
            if k in all_runs and all_runs[k]["t_end"] >= 2.45:
                r = all_runs[k]
                rows.append({
                    "name": k, "nx": r["nx"], "di_over_dx": None if math.isnan(r["di_over_dx"]) else round(r["di_over_dx"], 3),
                    "d_act": round(r["d_act"], 5), "d_over_dx": round(r["d_over_dx"], 3),
                    "ER_pk": round(r["ER_pk"], 4), "t_pk": round(r["t_pk"], 4),
                    "ER_1p0": round(r["ER_1p0"], 4), "ER_1p5": round(r["ER_1p5"], 4),
                    "Bm_max": round(r["Bm_max"], 4), "R_act": round(r["R_act"], 4),
                    "reb_amp": round(r["reb_amp"], 4), "dE_pct": round(r["dE_pct"], 3),
                })
                print(f"  [{label:13s}] {k:18s} nx={r['nx']:4d} d/dx={r['d_over_dx']:5.2f} ER_pk={r['ER_pk']:.4f} t_pk={r['t_pk']:.3f} <1>={r['ER_1p0']:.4f} <1.5>={r['ER_1p5']:.4f} Bm={r['Bm_max']:.4f} R_act={r['R_act']:.4f} reb={r['reb_amp']:.4f}")
        if rows:
            convergence_tables[label] = rows

    # 2. Primary & original-training calibrations
    k_L10_tr = "q512_hmhd_L10" if ("q512_hmhd_L10" in data and data["q512_hmhd_L10"]["t_end"] >= 1.8) else "q256_hmhd_L10"
    train_keys = ["q256_hmhd_L2p5", k_L10_tr, "q512_res_S500"]
    train_keys_orig = ["q256_hmhd_L2p5", "q256_hmhd_L10", "q512_res_S500"]

    th_A, th_A_dict = fit_ode(data, train_keys, res_mode="measured")
    th_SP, th_SP_dict = fit_ode(data, train_keys, res_mode="sp")
    th_A_orig, th_A_orig_dict = fit_ode(data, train_keys_orig, res_mode="measured")
    th_SP_orig, th_SP_orig_dict = fit_ode(data, train_keys_orig, res_mode="sp")

    # 3. Resistive rate-input sensitivity check at calibrated Mode A parameters (Review Point 1)
    res_rate_check = {}
    gA, LsA, cpA, cdiA, cdA, xcA = th_A
    for lab, rf in [("SP_None", None), ("R_0.01", 0.01), ("R_0.044", 0.044), ("R_0.50", 0.50)]:
        o = solve_coupled_ode(
            0.0, R_fast=rf, S_lam=1000.0,
            gamma_id=gA, L_s=LsA, c_p=cpA, c_di_gap=cdiA, c_damp=cdA, x_col=xcA,
        )
        res_rate_check[lab] = {m: round(o[m], 4) for m in METRICS}
    print("\n=== RESISTIVE R_fast SENSITIVITY CHECK (Lambda=0, S=1000, theta_modeA) ===")
    for lab, vals in res_rate_check.items():
        print(f"  {lab:8s}: {vals}")

    print(f"\n=== 4-ODE CALIBRATION ON {train_keys} ===")
    print("  Mode A    (measured R_act for ALL runs):", {k: round(v, 4) for k, v in th_A_dict.items()})
    print("  Mode A-SP (SP for res, R_act for Hall):", {k: round(v, 4) for k, v in th_SP_dict.items()})
    print(f"  [Comparison on original train {train_keys_orig}]")
    print("  Mode A    orig:", {k: round(v, 4) for k, v in th_A_orig_dict.items()})
    print("  Mode A-SP orig:", {k: round(v, 4) for k, v in th_SP_orig_dict.items()})

    # Primary evaluation list (including changed-amplitude runs & resolution checks)
    eval_keys = [k for k in [
        "q256_hmhd_L2p5", "q256_hmhd_L2p5_p005", "q256_hmhd_L2p5_p020",
        "q256_hmhd_L5", "q512_hmhd_L5",
        "q256_hmhd_L5_p002", "q256_hmhd_L5_p005", "q512_hmhd_L5_p005", "q256_hmhd_L5_p020",
        "q256_hmhd_L10", "q512_hmhd_L10", "q256_hmhd_L15", "q256_hmhd_L20", "q256_hmhd_L40",
        "q256_tenm_L2p5_k1", "q256_tenm_L5", "q256_tenm_L10", "q256_tenm_L20",
        "q256_tenm_L5_k02", "q256_tenm_L10_k02",
        "q512_res_S500", "q512_res_S500_p005", "q768_res_S500_p005", "q512_res_S500_p020", "q768_res_S500_p020",
        "q512_res_S1e3", "q1024_res_S1e3", "q512_res_S5e3",
    ] if k in data and data[k]["t_end"] >= 1.55]

    # Mode B: leakage-free HMHD R_blind computed ONLY from the two Hall training runs
    R_blind = {
        "hmhd": float(np.median([data[k]["R_act"] for k in ["q256_hmhd_L2p5", k_L10_tr]])),
        "tenm_k1": float(data["q256_tenm_L5"]["R_act"]),
        "tenm_k02": float(data["q256_tenm_L5_k02"]["R_act"]),
    }

    odeA, odeASP, odeB = {}, {}, {}
    odeA_orig, odeASP_orig = {}, {}
    for k in eval_keys:
        r = data[k]
        odeA[k] = eval_ode_mode(r, th_A, res_mode="measured")
        odeASP[k] = eval_ode_mode(r, th_SP, res_mode="sp")
        odeA_orig[k] = eval_ode_mode(r, th_A_orig, res_mode="measured")
        odeASP_orig[k] = eval_ode_mode(r, th_SP_orig, res_mode="sp")
        if r["model"] == "res":
            odeB[k] = eval_ode_mode(r, th_SP, res_mode="sp")
        else:
            bkey = "hmhd" if r["model"] == "hmhd" else ("tenm_k02" if "k02" in k else "tenm_k1")
            odeB[k] = eval_ode_mode(r, th_SP, res_mode="sp", R_override=R_blind[bkey])

    print("\n=== MODE A OUT-OF-SAMPLE (measured R_act for ALL runs, incl. resistive) ===")
    print(f"{'run':19s} {'sp':4s} {'ERpk P/O':>12s} {'tpk P/O':>10s} {'<ER1> P/O':>12s} {'<ER1.5>P/O':>12s} {'Bm P/O':>12s} {'reb P/O':>11s}")
    for k in eval_keys:
        r = data[k]
        o = odeA[k]
        sp = "TR" if k in train_keys else "TE"
        e15_p = f"{r['ER_1p5']:5.3f}" if not math.isnan(r["ER_1p5"]) else "  nan"
        print(f"{k:19s} {sp:4s} {r['ER_pk']:5.3f}/{o['ER_pk']:5.3f}  {r['t_pk']:4.2f}/{o['t_pk']:4.2f}  {r['ER_1p0']:5.3f}/{o['ER_1p0']:5.3f}  {e15_p}/{o['ER_1p5']:5.3f}  {r['Bm_max']:5.3f}/{o['Bm_max']:5.3f}  {r['reb_amp']:4.2f}/{o['reb_amp']:4.2f}")

    # Evaluation subsets (explicitly separating fixed pert=0.10 from changed-amplitude runs)
    k_res_best = "q1024_res_S1e3" if "q1024_res_S1e3" in data else "q512_res_S1e3"
    amp_all_7 = [k for k in [
        "q256_hmhd_L5_p002", "q256_hmhd_L5_p005", "q256_hmhd_L5_p020",
        "q256_hmhd_L2p5_p005", "q256_hmhd_L2p5_p020",
        "q512_res_S500_p005", "q512_res_S500_p020",
    ] if k in data and data[k]["t_end"] >= 2.45]
    subsets = {
        "pert010_2": ["q512_hmhd_L5", k_res_best],
        "hall_pert010_1": ["q512_hmhd_L5"],
        "res_pert010_1": [k_res_best],
        "hall_resolved_2": ["q512_hmhd_L5", "q256_hmhd_L5_p005"],
        "clean3_best": ["q512_hmhd_L5", "q256_hmhd_L5_p005", k_res_best],
        "clean3_q512": ["q512_hmhd_L5", "q256_hmhd_L5_p005", "q512_res_S1e3"],
        "amp_all_7": amp_all_7,
        "amp_hall_5": [k for k in amp_all_7 if data[k]["model"] == "hmhd"],
        "amp_L5_3": [k for k in ["q256_hmhd_L5_p002", "q256_hmhd_L5_p005", "q256_hmhd_L5_p020"] if k in data and data[k]["t_end"] >= 2.45],
        "amp_res_2": [k for k in amp_all_7 if data[k]["model"] == "res"],
        "heldout_all_9": ["q512_hmhd_L5", k_res_best] + amp_all_7,
        "mhd_res_dedup_7": [k for k in ["q512_hmhd_L5", "q256_hmhd_L5_p005", "q256_hmhd_L15", "q256_hmhd_L20", "q256_hmhd_L40", k_res_best, "q512_res_S5e3"] if k in data],
        "mhd_res_all_orig8": [k for k in ["q256_hmhd_L5", "q512_hmhd_L5", "q256_hmhd_L5_p005", "q256_hmhd_L15", "q256_hmhd_L20", "q256_hmhd_L40", "q512_res_S1e3", "q512_res_S5e3"] if k in data],
        "tenm_6": [k for k in ["q256_tenm_L2p5_k1", "q256_tenm_L5", "q256_tenm_L10", "q256_tenm_L20", "q256_tenm_L5_k02", "q256_tenm_L10_k02"] if k in data],
    }
    if "q512_hmhd_L5_p005" in data and data["q512_hmhd_L5_p005"]["t_end"] >= 2.45:
        subsets["clean3_best_q512p005"] = ["q512_hmhd_L5", "q512_hmhd_L5_p005", k_res_best]
        subsets["hall_resolved_2_q512p005"] = ["q512_hmhd_L5", "q512_hmhd_L5_p005"]
    if ("q512_hmhd_L5_p005" in data and data["q512_hmhd_L5_p005"]["t_end"] >= 2.45
            and "q768_res_S500_p020" in data and data["q768_res_S500_p020"]["t_end"] >= 2.45):
        subsets["amp_all_7_hi"] = [
            "q256_hmhd_L5_p002", "q512_hmhd_L5_p005", "q256_hmhd_L5_p020",
            "q256_hmhd_L2p5_p005", "q256_hmhd_L2p5_p020",
            "q512_res_S500_p005", "q768_res_S500_p020",
        ]

    # Simple pert-blind reference baselines (Ref-Base) AND leakage-free amplitude-aware linear-shift
    # references (Ref-LinShift) measured strictly from the 3 pert=0.10 training runs
    base_primary = simple_baseline_preds(data, "q256_hmhd_L2p5", k_L10_tr, "q512_res_S500", eval_keys)
    base_orig = simple_baseline_preds(data, "q256_hmhd_L2p5", "q256_hmhd_L10", "q512_res_S500", eval_keys)

    train_gamma_windows = {}
    for wlab, t0, t1 in [
        ("early_0.15_0.45", 0.15, 0.45),
        ("full_0.15_0.75", 0.15, 0.75),
        ("mid_0.30_0.70", 0.30, 0.70),
        ("late_0.45_0.75", 0.45, 0.75),
    ]:
        g_mean, g_per = measure_train_gamma(data, train_keys, t0, t1)
        train_gamma_windows[wlab] = dict(t0_tA=t0, t1_tA=t1, mean=round(g_mean, 4), per_run=g_per)
    sigma_ode_lin = (-cdA + math.sqrt(cdA * cdA + 4.0 * gA * gA)) / 2.0
    train_gamma_windows["ode_sigma_plus"] = dict(mean=round(sigma_ode_lin, 4))

    ls_early = linshift_baseline_preds(data, "q256_hmhd_L2p5", k_L10_tr, "q512_res_S500", eval_keys, train_gamma_windows["early_0.15_0.45"]["mean"], True)
    ls_full = linshift_baseline_preds(data, "q256_hmhd_L2p5", k_L10_tr, "q512_res_S500", eval_keys, train_gamma_windows["full_0.15_0.75"]["mean"], True)
    ls_mid = linshift_baseline_preds(data, "q256_hmhd_L2p5", k_L10_tr, "q512_res_S500", eval_keys, train_gamma_windows["mid_0.30_0.70"]["mean"], True)
    ls_late = linshift_baseline_preds(data, "q256_hmhd_L2p5", k_L10_tr, "q512_res_S500", eval_keys, train_gamma_windows["late_0.45_0.75"]["mean"], True)
    ls_ode = linshift_baseline_preds(data, "q256_hmhd_L2p5", k_L10_tr, "q512_res_S500", eval_keys, sigma_ode_lin, True)
    ls_full_noscale = linshift_baseline_preds(data, "q256_hmhd_L2p5", k_L10_tr, "q512_res_S500", eval_keys, train_gamma_windows["full_0.15_0.75"]["mean"], False)

    print("\n=== TRAINING-ONLY GROWTH RATES (for Ref-LinShift) ===")
    for wlab, winfo in train_gamma_windows.items():
        print(f"  {wlab:18s}: {winfo}")

    rmse_table = {}
    print("\n=== RMSE COMPARISON ACROSS SUBSETS AND SIMPLE / AMPLITUDE-AWARE REFERENCES ===")
    for sname, skeys in subsets.items():
        is_tenm = (sname == "tenm_6")
        rmse_table[sname] = {
            "keys": skeys,
            "modeA": compute_rmse(data, odeA, skeys),
            "modeA_SP": compute_rmse(data, odeASP, skeys),
            "modeB": compute_rmse(data, odeB, skeys),
            "baseline_primary": None if is_tenm else compute_rmse(data, base_primary, skeys),
            "linshift_early": None if is_tenm else compute_rmse(data, ls_early, skeys),
            "linshift_full": None if is_tenm else compute_rmse(data, ls_full, skeys),
            "linshift_mid": None if is_tenm else compute_rmse(data, ls_mid, skeys),
            "linshift_late": None if is_tenm else compute_rmse(data, ls_late, skeys),
            "linshift_ode_sigma": None if is_tenm else compute_rmse(data, ls_ode, skeys),
            "linshift_full_noscale": None if is_tenm else compute_rmse(data, ls_full_noscale, skeys),
            "modeA_orig_train": compute_rmse(data, odeA_orig, skeys),
            "modeA_SP_orig_train": compute_rmse(data, odeASP_orig, skeys),
            "baseline_orig_train": None if is_tenm else compute_rmse(data, base_orig, skeys),
        }
        print(f"\nSubset: {sname} ({skeys})")
        print("  Mode A    (meas R all):", rmse_table[sname]["modeA"])
        print("  Mode A-SP (SP for res):", rmse_table[sname]["modeA_SP"])
        print("  Mode B    (blind)     :", rmse_table[sname]["modeB"])
        if not is_tenm:
            print("  Ref-Base  (pert-blind):", rmse_table[sname]["baseline_primary"])
            if any(abs(data[k]["pert"] - 0.1) > 1e-9 for k in skeys):
                print("  Ref-LinShift (full)   :", rmse_table[sname]["linshift_full"])
                print("  Ref-LinShift (late)   :", rmse_table[sname]["linshift_late"])

    # Parameter non-identifiability check (swapped 3-run training set)
    alt_train = ["q512_hmhd_L5", k_L10_tr, k_res_best]
    th_alt, th_alt_dict = fit_ode(data, alt_train, res_mode="measured")
    odeA_alt = {k: eval_ode_mode(data[k], th_alt, res_mode="measured") for k in eval_keys}
    alt_eval_keys = [k for k in ["q256_hmhd_L2p5", "q256_hmhd_L5_p005", "q512_res_S500"] if k in data]
    identifiability_check = {
        "alt_train_keys": alt_train,
        "theta_alt": th_alt_dict,
        "rmse_on_heldout_orig_train": compute_rmse(data, odeA_alt, alt_eval_keys),
    }
    print(f"\n=== IDENTIFIABILITY CHECK (alt train {alt_train}) ===")
    print("  theta_alt:", {k: round(v, 4) for k, v in th_alt_dict.items()})
    print("  RMSE on held-out", alt_eval_keys, ":", identifiability_check["rmse_on_heldout_orig_train"])

    # 4. Window-dependent log-log exponents
    print("\n=== WINDOW-DEPENDENT LOG-LOG EXPONENTS d ln<ER>/d ln(L/di) ===")
    exp_table = {}
    for label, keys in [
        ("HMHD q256 (2.5..20)", ["q256_hmhd_L2p5", "q256_hmhd_L5", "q256_hmhd_L10", "q256_hmhd_L15", "q256_hmhd_L20"]),
        ("HMHD best (2.5..10)", ["q256_hmhd_L2p5", "q512_hmhd_L5", k_L10_tr]),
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

    # 5. ODE (Lambda, R_fast) phase diagram & rebound boundary (using primary Mode A theta)
    gamma_id, L_s, c_p, c_di_gap, c_damp, x_col = th_A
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

    print("\n=== ODE REBOUND BOUNDARY (Mode A theta, reb_amp > 0.08 lam) ===")
    reb_bounds = {}
    for R_test in [0.04, 0.06, 0.08, 0.10, 0.12, 0.15, 0.20, 0.25, 0.30]:
        idx = int(np.argmin(np.abs(R_grid - R_test)))
        hits = lam_grid[reb_map[idx] > 0.08]
        lc = float(hits[0]) if len(hits) else None
        reb_bounds[f"{R_grid[idx]:.2f}"] = lc
        print(f"  R_fast={R_grid[idx]:.2f}: Lambda_c={f'{lc:.1f}' if lc else 'none':>5s}, Bm(L=40)={Bm_map[idx, np.argmin(abs(lam_grid-40))]:.3f}, reb(L=40)={reb_map[idx, np.argmin(abs(lam_grid-40))]:.2f}")

    print("\n=== ODE c_damp sensitivity at Lambda=20, R_fast=0.08 (PIC-like) ===")
    cdamp_sens = {}
    for cd in [0.05, 0.15, c_damp, 0.40]:
        o = solve_coupled_ode(20.0, R_fast=0.08, gamma_id=gamma_id, L_s=L_s, c_p=c_p, c_di_gap=c_di_gap, c_damp=cd, x_col=x_col)
        cdamp_sens[f"{cd:.3f}"] = dict(Bm_max=round(o["Bm_max"], 3), ER_pk=round(o["ER_pk"], 3), reb_amp=round(o["reb_amp"], 3))
        print(f"  c_damp={cd:.3f}: Bm_max={o['Bm_max']:.3f}, ER_pk={o['ER_pk']:.3f}, reb_amp={o['reb_amp']:.3f}")

    # 6. Save JSON summary
    summary = dict(
        geom_p002=geom(0.4, 0.2, 0.02),
        geom_p005=geom(0.4, 0.2, 0.05),
        geom_p010=G,
        geom_p020=geom(0.4, 0.2, 0.20),
        train_keys=train_keys,
        train_keys_orig=train_keys_orig,
        train_gamma_windows=train_gamma_windows,
        theta_modeA=th_A_dict,
        theta_modeA_SP=th_SP_dict,
        theta_modeA_orig=th_A_orig_dict,
        theta_modeA_SP_orig=th_SP_orig_dict,
        R_blind=R_blind,
        resistive_rate_sensitivity_check=res_rate_check,
        rmse_comparison=rmse_table,
        convergence_tables=convergence_tables,
        identifiability_check=identifiability_check,
        window_exponents=exp_table,
        topological_ceilings=ceilings,
        rebound_boundary_Lambda_c=reb_bounds,
        cdamp_sensitivity_L20_R008=cdamp_sens,
        runs={k: {mk: mv for mk, mv in v.items() if mk != "d"} for k, v in data.items()},
        ref_full_runs={k: {mk: mv for mk, mv in v.items() if mk != "d"} for k, v in ref_full.items()},
        odeA_preds={k: {mk: mv for mk, mv in v.items() if mk not in ("t_tA", "x_X_sep", "phi", "Bm", "ER")} for k, v in odeA.items()},
        odeASP_preds={k: {mk: mv for mk, mv in v.items() if mk not in ("t_tA", "x_X_sep", "phi", "Bm", "ER")} for k, v in odeASP.items()},
        odeB_preds={k: {mk: mv for mk, mv in v.items() if mk not in ("t_tA", "x_X_sep", "phi", "Bm", "ER")} for k, v in odeB.items()},
        base_primary_preds=base_primary,
        linshift_full_preds=ls_full,
        linshift_late_preds=ls_late,
    )
    with open(f"{out_dir}/results_summary.json", "w") as f:
        json.dump(summary, f, indent=2)

    # 7. Figure 1: coalescence_coupling.png (4 panels)
    fig, axes = plt.subplots(2, 2, figsize=(11.8, 8.8), dpi=150)

    # (a) Bm(t) PDE vs out-of-sample ODE Mode A
    ax = axes[0, 0]
    res_plot_key = "q1024_res_S1e3" if "q1024_res_S1e3" in data else "q512_res_S1e3"
    res_plot_lab = "Res S=10³ q1024 (TE)" if res_plot_key == "q1024_res_S1e3" else "Res S=10³ q512 (TE)"
    for k, col, lab in [
        ("q256_hmhd_L2p5", "C0", "HMHD Λ=2.5 (TR)"),
        ("q512_hmhd_L5",   "C1", "HMHD Λ=5 q512 (TE)"),
        (k_L10_tr,         "C2", f"HMHD Λ=10 {'q512' if '512' in k_L10_tr else 'q256'} (TR)"),
        (res_plot_key,     "k",  res_plot_lab),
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
    ax.set_title("(a) Pileup field: PDE (solid) vs 4-ODE Mode A (dashed)")
    ax.legend(fontsize=7.0, ncol=2); ax.grid(alpha=0.25)

    # (b) Bm_max & ER_pk vs Lambda (open markers = grid-limited: di/dx < 2 or delta/dx < 1.10)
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
            ok_res = (data[k]["di_over_dx"] >= 2.0) and (data[k]["d_over_dx"] >= 1.10)
            mfc = col if ok_res else "white"
            ax.plot(data[k]["Lambda"], data[k]["Bm_max"], "o", color=col, mfc=mfc, ms=6.5, mew=1.3)
            ax.plot(data[k]["Lambda"], data[k]["ER_pk"], "s", color=col, mfc=mfc, ms=6.0, mew=1.3)
    for k in ["q512_hmhd_L5", "q512_hmhd_L10"]:
        if k in data and data[k]["t_end"] >= 1.3:
            ax.plot(data[k]["Lambda"], data[k]["Bm_max"], "*", color="gold", mec="k", ms=11, zorder=6, label=("HMHD q512" if k == "q512_hmhd_L5" else None))
            ax.plot(data[k]["Lambda"], data[k]["ER_pk"], "*", color="cyan", mec="k", ms=10, zorder=6)
    ax.axhline(bm_ceil, color="k", ls=":", lw=1.0, label=rf"Res ceiling ${bm_ceil:.2f}$")
    ax.set_xscale("log"); ax.set_xlabel(r"$\Lambda = \lambda / d_i$")
    ax.set_ylabel(r"$B_{m,\max}/B_0$  and  $E_R^{\rm pk}$")
    ax.set_title(r"(b) Pileup compensation (open: grid-lim., ★: q512)")
    ax.legend(fontsize=7.0, ncol=2); ax.grid(alpha=0.25)

    # (c) Window-averaged <ER> vs Lambda (open markers for grid-limited q256 runs)
    ax = axes[1, 0]
    ks = [k for k in ["q256_hmhd_L2p5","q256_hmhd_L5","q256_hmhd_L10","q256_hmhd_L15","q256_hmhd_L20","q256_hmhd_L40"] if k in data]
    xs = [data[k]["Lambda"] for k in ks]
    for tw, col, mk in [(1.0, "C0", "o"), (1.5, "C1", "s"), (2.0, "C2", "^"), (2.5, "C4", "d")]:
        key = f"ER_{str(tw).replace('.', 'p')}"
        ys = [data[k][key] for k in ks]
        ax.plot(xs, ys, "-", color=col, lw=1.3, alpha=0.85, label=rf"$\langle E_R\rangle_{{{tw}t_A}}$ (slope {exp_table['HMHD q256 (2.5..20)'][f'{tw:.2f}tA']:+.2f})")
        for k, xval, yval in zip(ks, xs, ys):
            ok_res = (data[k]["di_over_dx"] >= 2.0) and (data[k]["d_over_dx"] >= 1.10)
            ax.plot(xval, yval, mk, color=col, mfc=(col if ok_res else "white"), ms=6.0, mew=1.3)
        ax.axhline(G["phi0"] / (tw * T_A * NORM_ER), color=col, ls=":", lw=0.85, alpha=0.7)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel(r"$\Lambda = \lambda / d_i$"); ax.set_ylabel(r"$\langle E_R \rangle_{T_{\rm win}}$")
    ax.set_title("(c) Window-dependent scaling (open: grid-lim. q256)")
    ax.legend(fontsize=7.2); ax.grid(alpha=0.25, which="both")

    # (d) (Lambda, R_fast) phase diagram with rebound contour & PDE points
    ax = axes[1, 1]
    im = ax.pcolormesh(lam_grid, R_grid, Bm_map, shading="auto", cmap="viridis")
    plt.colorbar(im, ax=ax, label=r"ODE $B_{m,\max}/B_0$")
    if np.any(reb_map > 0.08) and np.any(reb_map <= 0.08):
        cs = ax.contour(lam_grid, R_grid, reb_map, levels=[0.08, 0.25], colors=["white", "yellow"], linewidths=[2.0, 1.4], linestyles=["--", ":"])
        ax.clabel(cs, fmt={0.08: "reb=0.08", 0.25: "0.25"}, fontsize=7)
    for k, col in [("q256_hmhd_L2p5","cyan"),("q512_hmhd_L5","cyan"),(k_L10_tr,"cyan"),("q256_hmhd_L20","cyan"),
                   ("q256_tenm_L5","orange"),("q256_tenm_L10","orange"),("q256_tenm_L5_k02","red"),("q256_tenm_L10_k02","red")]:
        if k in data:
            mfc = col if data[k]["rebound"] else "none"
            ax.plot(data[k]["Lambda"], min(0.355, data[k]["R_act"]), "o", mec=col, mfc=mfc, ms=7, mew=1.5)
    for k in ["q512_res_S500", res_plot_key, "q512_res_S5e3"]:
        if k in data:
            ax.plot(70.0, data[k]["R_act"], "s", mec="white", mfc="red" if data[k]["rebound"] else "none", ms=7, mew=1.4)
    ax.axhline(0.09, color="red", ls="--", lw=1.0, alpha=0.8, label=r"PIC ref $R_{\rm fast}\approx 0.09$")
    ax.set_xscale("log"); ax.set_xlabel(r"$\Lambda = \lambda / d_i$ (res placed at $\Lambda=70$)"); ax.set_ylabel(r"$R_{\rm fast}$ / $R_{\rm act}$")
    ax.set_title("(d) ODE pileup & rebound boundary (white: bounce >0.08λ)")
    ax.legend(fontsize=7.2, loc="upper right")

    fig.tight_layout()
    fig.savefig(f"{out_dir}/coalescence_coupling.png", dpi=150)
    plt.close(fig)

    # 8. Figure 2: convergence_and_bounce.png (4 panels)
    fig, axes = plt.subplots(2, 2, figsize=(11.8, 8.4), dpi=150)

    # (a) Grid convergence: HMHD L5, HMHD L10, Res S=1e3 (128 -> 256 -> 512 -> 1024)
    ax = axes[0, 0]
    for k, ls, col, lw, lab in [
        ("q256_hmhd_L5",   "--", "C0", 1.3, "HMHD Λ=5 q256"),
        ("q512_hmhd_L5",   "-",  "C0", 1.6, "HMHD Λ=5 q512"),
        ("q256_hmhd_L10",  "--", "C2", 1.3, "HMHD Λ=10 q256"),
        ("q512_hmhd_L10",  "-",  "C2", 1.6, "HMHD Λ=10 q512"),
        ("res_S1e3_128",   ":",  "0.5",1.2, "Res S=10³ 128"),
        ("q256_res_S1e3",  "-.", "0.3",1.2, "Res S=10³ q256"),
        ("q512_res_S1e3",  "--", "k",  1.4, "Res S=10³ q512"),
        ("q1024_res_S1e3", "-",  "C3", 1.8, "Res S=10³ q1024"),
    ]:
        if k in all_runs:
            er = np.convolve(all_runs[k]["d"]["E_R"], np.ones(5)/5.0, mode="same")
            ax.plot(all_runs[k]["d"]["t_tA"], er, ls=ls, color=col, lw=lw, label=lab)
    ax.set_xlabel(r"$t / t_A$"); ax.set_ylabel(r"$E_R(t)$")
    ax.set_title("(a) Resolution convergence: HMHD Λ=5,10 & Res S=10³")
    ax.legend(fontsize=6.8, ncol=2); ax.grid(alpha=0.25)

    # (b) Island separation x_X_sep(t): rebound in resistive vs stall in 10m vs monotonic HMHD
    ax = axes[0, 1]
    res_b_items = [
        ("q512_hmhd_L5",    "C0", "-",  "HMHD Λ=5 q512"),
        ("q256_tenm_L10_k02","C3","-",  "10m Λ=10 k=0.2 (stall)"),
        ("q512_res_S500",   "C2", "-",  f"Res S=500 q512 (+{data['q512_res_S500']['reb_amp']:.2f}λ)"),
        ("q512_res_S1e3",   "C1", ":",  f"Res S=10³ q512 (+{data['q512_res_S1e3']['reb_amp']:.2f}λ)"),
    ]
    if "q1024_res_S1e3" in data:
        res_b_items.append(("q1024_res_S1e3", "C1", "-", f"Res S=10³ q1024 (+{data['q1024_res_S1e3']['reb_amp']:.2f}λ)"))
    res_b_items.append(("q512_res_S5e3", "k", "-", f"Res S=5×10³ q512 (+{data['q512_res_S5e3']['reb_amp']:.2f}λ)"))
    for k, col, ls, lab in res_b_items:
        if k in data:
            ax.plot(data[k]["d"]["t_tA"], data[k]["d"]["x_X_sep"], color=col, ls=ls, lw=1.6, label=lab)
            if k in odeA and ls == "-":
                ax.plot(odeA[k]["t_tA"], odeA[k]["x_X_sep"], color=col, lw=1.1, ls="--", alpha=0.8)
    ax.set_xlabel(r"$t / t_A$"); ax.set_ylabel(r"$x_{X,\rm sep}(t) / \lambda$")
    ax.set_title("(b) Separation & bounce: PDE (solid) vs 4-ODE Mode A (dashed)")
    ax.set_ylim(0, 6.2); ax.legend(fontsize=6.8); ax.grid(alpha=0.25)

    # (c) Out-of-sample perturbation amplitude sweep at HMHD Lambda=5 (pert = 0.02, 0.05, 0.10, 0.20)
    ax = axes[1, 0]
    for k, col, lab in [
        ("q256_hmhd_L5_p020", "C2", "pert=0.20 PDE"),
        ("q512_hmhd_L5",      "C0", "pert=0.10 PDE (q512)"),
        ("q256_hmhd_L5_p005", "C3", "pert=0.05 PDE"),
        ("q256_hmhd_L5_p002", "C4", "pert=0.02 PDE"),
    ]:
        if k in data and data[k]["t_end"] >= 2.45:
            er = np.convolve(data[k]["d"]["E_R"], np.ones(5)/5.0, mode="same")
            ax.plot(data[k]["d"]["t_tA"], er, color=col, lw=1.6, label=lab)
            if k in odeA:
                ax.plot(odeA[k]["t_tA"], odeA[k]["ER"], color=col, lw=1.2, ls="--", alpha=0.85)
    ax.set_xlabel(r"$t / t_A$"); ax.set_ylabel(r"$E_R(t)$")
    ax.set_title(r"(c) Amplitude sweep at $\Lambda=5$: PDE (solid) vs 4-ODE (dashed)")
    ax.legend(fontsize=6.8, ncol=2); ax.grid(alpha=0.25)

    # (d) Energy partition: bulk E_kin vs thermal heating Delta E_th (HMHD vs 10m)
    ax = axes[1, 1]
    for k, col, lab in [
        ("q512_hmhd_L5",     "C0", "HMHD Λ=5 q512"),
        ("q256_tenm_L5",     "C1", "10m Λ=5 k=1.0"),
        ("q256_tenm_L5_k02", "C3", "10m Λ=5 k=0.2"),
        (k_L10_tr,           "C2", f"HMHD Λ=10 {'q512' if '512' in k_L10_tr else 'q256'}"),
        ("q256_tenm_L10_k02","C4", "10m Λ=10 k=0.2"),
    ]:
        if k in data:
            d = data[k]["d"]
            ax.plot(d["t_tA"], d["E_kin"], color=col, lw=1.6, label=rf"{lab} $E_{{\rm kin}}$")
            ax.plot(d["t_tA"], d["E_th"] - d["E_th"][0], color=col, lw=1.2, ls="--")
    ax.set_xlim(0, 1.8); ax.set_xlabel(r"$t / t_A$"); ax.set_ylabel(r"$E_{\rm kin}$ (solid), $\Delta E_{\rm th}$ (dashed)")
    ax.set_title("(d) Ion nongyrotropic heating vs bulk kinetic drive")
    ax.legend(fontsize=6.8, ncol=2); ax.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(f"{out_dir}/convergence_and_bounce.png", dpi=150)
    plt.close(fig)

    # 9. Figure 3: amplitude_scaling.png (4 panels: multi-amplitude PDE vs 4-ODE vs Ref-LinShift)
    if len(amp_all_7) >= 4:
        fig, axes = plt.subplots(2, 2, figsize=(11.8, 8.4), dpi=150)

        # (a) Peak time t_pk vs pert across HMHD L=5, HMHD L=2.5, Res S=500
        ax = axes[0, 0]
        series = [
            ("HMHD Λ=5",   ["q256_hmhd_L5_p002", "q256_hmhd_L5_p005", "q512_hmhd_L5", "q256_hmhd_L5_p020"], "C0", "o"),
            ("HMHD Λ=2.5", ["q256_hmhd_L2p5_p005", "q256_hmhd_L2p5", "q256_hmhd_L2p5_p020"],               "C2", "s"),
            ("Res S=500",  ["q512_res_S500_p005", "q512_res_S500", "q512_res_S500_p020"],                  "C3", "^"),
        ]
        for lab, ks, col, mk in series:
            ks_ok = [k for k in ks if k in data and data[k]["t_end"] >= 2.45]
            ps = [data[k]["pert"] for k in ks_ok]
            ax.plot(ps, [data[k]["t_pk"] for k in ks_ok], f"-{mk}", color=col, lw=1.7, ms=6.5, label=f"{lab} PDE")
            ax.plot(ps, [odeA[k]["t_pk"] for k in ks_ok], "--", color=col, lw=1.3, alpha=0.85, label=f"{lab} 4-ODE")
        # Overlay Ref-LinShift (late g=0.186) on HMHD L=5
        ks_l5 = [k for k in ["q256_hmhd_L5_p002", "q256_hmhd_L5_p005", "q512_hmhd_L5", "q256_hmhd_L5_p020"] if k in data]
        ax.plot([data[k]["pert"] for k in ks_l5], [ls_late[k]["t_pk"] for k in ks_l5], "k:", lw=1.6, label=r"Ref-LinShift ($\gamma_{\rm late}=0.186$, $\Lambda=5$)")
        ax.plot([data[k]["pert"] for k in ks_l5], [ls_full[k]["t_pk"] for k in ks_l5], "0.5", ls="-.", lw=1.3, label=r"Ref-LinShift ($\gamma_{\rm full}=0.237$, $\Lambda=5$)")
        ax.set_xscale("log"); ax.set_xlabel("Perturbation amplitude (pert)"); ax.set_ylabel(r"$t_{\rm pk} / t_A$")
        ax.set_title(r"(a) Onset timing $t_{\rm pk}(\mathrm{pert})$: PDE vs 4-ODE vs Ref-LinShift")
        ax.legend(fontsize=6.4, ncol=2); ax.grid(alpha=0.25, which="both")

        # (b) Peak pileup B_{m,max} vs pert (opposite trend in PDE vs 4-ODE!)
        ax = axes[0, 1]
        for lab, ks, col, mk in series:
            ks_ok = [k for k in ks if k in data and data[k]["t_end"] >= 2.45]
            ps = [data[k]["pert"] for k in ks_ok]
            ax.plot(ps, [data[k]["Bm_max"] for k in ks_ok], f"-{mk}", color=col, lw=1.7, ms=6.5, label=f"{lab} PDE")
            ax.plot(ps, [odeA[k]["Bm_max"] for k in ks_ok], "--", color=col, lw=1.3, alpha=0.85, label=f"{lab} 4-ODE")
        ax.set_xscale("log"); ax.set_xlabel("Perturbation amplitude (pert)"); ax.set_ylabel(r"$B_{m,\max} / B_0$")
        ax.set_title(r"(b) Pileup $B_{m,\max}(\mathrm{pert})$: opposite sign in 4-ODE")
        ax.legend(fontsize=6.8, ncol=2); ax.grid(alpha=0.25, which="both")

        # (c) Peak rate E_R^pk vs pert (opposite trend in PDE vs 4-ODE!)
        ax = axes[1, 0]
        for lab, ks, col, mk in series:
            ks_ok = [k for k in ks if k in data and data[k]["t_end"] >= 2.45]
            ps = [data[k]["pert"] for k in ks_ok]
            ax.plot(ps, [data[k]["ER_pk"] for k in ks_ok], f"-{mk}", color=col, lw=1.7, ms=6.5, label=f"{lab} PDE")
            ax.plot(ps, [odeA[k]["ER_pk"] for k in ks_ok], "--", color=col, lw=1.3, alpha=0.85, label=f"{lab} 4-ODE")
        ax.set_xscale("log"); ax.set_xlabel("Perturbation amplitude (pert)"); ax.set_ylabel(r"$E_R^{\rm pk}$")
        ax.set_title(r"(c) Peak rate $E_R^{\rm pk}(\mathrm{pert})$: opposite sign in 4-ODE")
        ax.legend(fontsize=6.8, ncol=2); ax.grid(alpha=0.25, which="both")

        # (d) Resistive S=500 separation x_X_sep(t) across pert = 0.05, 0.10, 0.20 (rebound sign reversal!)
        ax = axes[1, 1]
        for k, col, lab in [
            ("q512_res_S500_p005", "C0", f"pert=0.05 PDE (reb {data['q512_res_S500_p005']['reb_amp']:.2f}λ)"),
            ("q512_res_S500",      "C2", f"pert=0.10 PDE (reb {data['q512_res_S500']['reb_amp']:.2f}λ)"),
            ("q512_res_S500_p020", "C3", f"pert=0.20 PDE (reb {data['q512_res_S500_p020']['reb_amp']:.2f}λ)"),
        ]:
            if k in data and data[k]["t_end"] >= 2.45:
                ax.plot(data[k]["d"]["t_tA"], data[k]["d"]["x_X_sep"], color=col, lw=1.7, label=lab)
                ax.plot(odeA[k]["t_tA"], odeA[k]["x_X_sep"], color=col, lw=1.2, ls="--", alpha=0.85,
                        label=f"pert={data[k]['pert']:.2f} 4-ODE (reb {odeA[k]['reb_amp']:.2f}λ)")
        if "q768_res_S500_p020" in data and data["q768_res_S500_p020"]["t_end"] >= 2.45:
            ax.plot(data["q768_res_S500_p020"]["d"]["t_tA"], data["q768_res_S500_p020"]["d"]["x_X_sep"],
                    "k:", lw=1.4, label=f"pert=0.20 q768 (reb {data['q768_res_S500_p020']['reb_amp']:.2f}λ)")
        ax.set_xlabel(r"$t / t_A$"); ax.set_ylabel(r"$x_{X,\rm sep}(t) / \lambda$")
        ax.set_title(r"(d) Res $S_\lambda=500$ rebound vs pert: PDE rises, 4-ODE drops")
        ax.set_ylim(0, 6.2); ax.legend(fontsize=6.5); ax.grid(alpha=0.25)

        fig.tight_layout()
        fig.savefig(f"{out_dir}/amplitude_scaling.png", dpi=150)
        plt.close(fig)

    print(f"\nSaved {out_dir}/results_summary.json, data/master_table.csv, coalescence_coupling.png, convergence_and_bounce.png, amplitude_scaling.png")


if __name__ == "__main__":
    main()
