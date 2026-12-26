"""Comprehensive analysis of PC-007135 per-tracer Ohm's-law work decomposition and energy spectra."""
import json, os, sys
import numpy as np
import pandas as pd

def ratio_sem(num, den):
    n = len(num)
    if n < 2:
        return 0.0
    m = np.mean(num) / np.maximum(1e-30, np.mean(den))
    r = (num - m * den) / np.maximum(1e-30, np.mean(den))
    return float(np.std(r, ddof=1) / np.sqrt(n))

def analyze_run(outdir, t_min_ci=0.0):
    p = json.load(open(os.path.join(outdir, "params.json")))
    ts = pd.read_csv(os.path.join(outdir, "timeseries.csv"))
    ht = pd.read_csv(os.path.join(outdir, "tracers_thresh.csv"))
    sp = pd.read_csv(os.path.join(outdir, "spectra.csv"))

    er = np.gradient(ts["psi_rec"].values, ts["t_ci"].values)
    er_pk = float(np.max(er))
    er_mean_late = float(np.mean(er[ts["t_ci"].values >= 0.3 * ts["t_ci"].iloc[-1]]))
    rel_dE = float(np.max(np.abs(ts["rel_dE"].values)))
    Ke0 = float(ts["K_e"].iloc[0])
    dE_Ke0 = float(np.max(np.abs(ts["E_tot"].values - ts["E_tot"].iloc[0])) / Ke0)
    max_divE = float(np.max(ts["divE_err"].values))

    ebin = np.array([float(c) for c in sp.columns[1:]])
    f0 = sp.iloc[0, 1:].values.astype(float)
    ff = sp.iloc[-1, 1:].values.astype(float)
    # Local spectral slope p = -d log(f) / d log(eps) (where f = dN/dlogeps / eps)
    # Note spectra.csv stores weighted counts in log-spaced bins => f_log = dN/dlogeps ~ dN/deps * eps
    # So physical dN/deps = hist / eps -> p = -d log(hist/eps) / d log(eps)
    dndE0 = f0 / ebin
    dndEf = ff / ebin
    with np.errstate(divide="ignore", invalid="ignore"):
        enh = np.where(f0 > 20, ff / np.maximum(1e-30, f0), np.nan)
        logE = np.log(ebin)
        p_loc = np.where(dndEf > 0, -np.gradient(np.log(np.maximum(1e-30, dndEf)), logE), np.nan)
    hi_mask = ff > 0
    eps_max_spec = float(ebin[hi_mask][-1]) if np.any(hi_mask) else 0.0
    hi10_mask = (ff / np.max(ff) > 1e-4)
    eps_1e4 = float(ebin[hi10_mask][-1]) if np.any(hi10_mask) else 0.0
    # Nonthermal excess onset: lowest eps >= 2.5 where ff/f0 >= 2
    nt_mask = (ebin >= 2.5) & (f0 > 5) & (ff >= 2.0 * f0)
    eps_nt2 = float(ebin[nt_mask][0]) if np.any(nt_mask) else float("nan")
    nt5_mask = (ebin >= 2.5) & (f0 > 5) & (ff >= 5.0 * f0)
    eps_nt5 = float(ebin[nt5_mask][0]) if np.any(nt5_mask) else float("nan")

    # Energy-based nonthermal fraction above 5 Te and 10 Te
    dN_tot = np.sum(ff)
    E_tot_e = np.sum(ff * ebin)
    fN_5 = float(np.sum(ff[ebin >= 5.0]) / dN_tot)
    fE_5 = float(np.sum((ff * ebin)[ebin >= 5.0]) / E_tot_e)
    fN_10 = float(np.sum(ff[ebin >= 10.0]) / dN_tot)
    fE_10 = float(np.sum((ff * ebin)[ebin >= 10.0]) / E_tot_e)

    # Also compute exact 0.2 m_i v_A^2 / Te0 = 0.4 / beta_e (Zhang et al. 2021/2024 scaling)
    eps_le_zhang = 0.4 / p["beta_e"]

    rows = []
    for thr in sorted(ht["thr_Te"].unique()):
        sub = ht[(ht["thr_Te"] == thr) & (ht["is_up"] == 1) & (ht["eps0_Te"] <= 2.0) & (ht["t_ci"] >= t_min_ci)]
        sub_all = ht[(ht["thr_Te"] == thr) & (ht["eps0_Te"] <= 2.0) & (ht["t_ci"] >= t_min_ci)]
        used_tag = "up"
        if len(sub) < 10:
            sub = sub_all
            used_tag = "all"
        if len(sub) < 5:
            continue
        dE = (sub["eps_Te"] - sub["eps0_Te"]).values
        Wtot = (sub["Wid_Te"] + sub["Wni_Te"]).values
        Wni = sub["Wni_Te"].values
        Wid = sub["Wid_Te"].values
        Wnie = sub["Wnie_Te"].values
        Whall = sub["Whall_Te"].values
        Wpar = sub["Wpar_Te"].values
        Wperp = sub["Wperp_Te"].values
        Wnip = sub["Wniperp_Te"].values
        mW = float(np.mean(Wtot))
        frac_ni = Wni / np.maximum(1e-12, Wtot)
        frac_nie = Wnie / np.maximum(1e-12, Wtot)
        frac_par = Wpar / np.maximum(1e-12, Wtot)
        rows.append({
            "thr_Te": float(thr),
            "pop": used_tag,
            "n_up": int(len(sub)),
            "n_all": int(len(sub_all)),
            "mean_dE": float(np.mean(dE)),
            "f_ni": float(np.mean(Wni) / mW),
            "f_ni_se": ratio_sem(Wni, Wtot),
            "f_id": float(np.mean(Wid) / mW),
            "f_nie": float(np.mean(Wnie) / mW),
            "f_nie_se": ratio_sem(Wnie, Wtot),
            "f_hall": float(np.mean(Whall) / mW),
            "f_par": float(np.mean(Wpar) / mW),
            "f_par_se": ratio_sem(Wpar, Wtot),
            "f_perp": float(np.mean(Wperp) / mW),
            "f_niperp": float(np.mean(Wnip) / mW),
            "med_f_ni": float(np.median(frac_ni)),
            "med_f_nie": float(np.median(frac_nie)),
            "med_f_par": float(np.median(frac_par)),
            "p_ni_ge_09": float(np.mean(frac_ni >= 0.9)),
            "p_ni_ge_05": float(np.mean(frac_ni >= 0.5)),
            "p_nie_ge_09": float(np.mean(frac_nie >= 0.9)),
            "p_par_ge_05": float(np.mean(frac_par >= 0.5)),
            "closure_max": float(np.max(np.abs(Wtot - dE))),
        })

    print(f"\n=== {os.path.basename(outdir)} (Bg/B0={p['bg_ratio']}, beta_e={p['beta_e']}, mi={p['mi']}, Lx={p['Lx_di']}, dx={p['dx']}, ppc={p['ppc']}, ms={p['mom_smooth']}, me={p['mom_every']}) ===")
    print(f"  ER_pk={er_pk:.4f}, ER_late={er_mean_late:.4f}, psi_f={ts['psi_rec'].iloc[-1]:.3f}, max|dE/E0|={rel_dE:.3e}, max|dE/Ke0|={dE_Ke0:.3e}, max_divE={max_divE:.2e}, closure_Te={p['max_closure_err_Te']:.2e}")
    print(f"  Spec: eps_hi={eps_max_spec:.1f} Te, eps_1e-4={eps_1e4:.1f} Te, eps(2x)={eps_nt2:.2f} Te, eps(5x)={eps_nt5:.2f} Te, Zhang_0.2miVa2={eps_le_zhang:.1f} Te, fN/fE(>=5Te)={100*fN_5:.2f}%/{100*fE_5:.2f}%, (>=10Te)={100*fN_10:.2f}%/{100*fE_10:.2f}%")
    if rows:
        df = pd.DataFrame(rows)
        cols = ["thr_Te","pop","n_up","f_ni","f_ni_se","f_id","f_nie","f_hall","f_par","f_perp","f_niperp","med_f_ni","p_ni_ge_09"]
        print(df[cols].to_string(index=False, float_format=lambda x: f"{x:.3f}"))

    sub_ts = ts[ts["t_ci"] >= 0.4 * ts["t_ci"].iloc[-1]]
    pt = float(sub_ts["Pe_tot"].mean())
    eul = {}
    if abs(pt) > 1e-12:
        eul = {k: float(sub_ts[f"Pe_{k}"].mean() / pt) for k in ["id", "ni", "nie", "hall", "par", "perp"]}
        eul["Pe_tot"] = pt
        print(f"  Eulerian Pe (t>=40%): Pe_tot={pt:.4f}, f_id={eul['id']:.3f}, f_ni={eul['ni']:.3f}, f_nie={eul['nie']:.3f}, f_hall={eul['hall']:.3f}, f_par={eul['par']:.3f}, f_perp={eul['perp']:.3f}")
    return {
        "name": os.path.basename(outdir), "params": p, "er_pk": er_pk, "er_late": er_mean_late,
        "psi_f": float(ts["psi_rec"].iloc[-1]), "rel_dE": rel_dE, "dE_Ke0": dE_Ke0,
        "eps_hi": eps_max_spec, "eps_1e4": eps_1e4, "eps_nt2": eps_nt2, "eps_nt5": eps_nt5,
        "fN_5": fN_5, "fE_5": fE_5, "fN_10": fN_10, "fE_10": fE_10,
        "eul": eul, "rows": rows,
    }

if __name__ == "__main__":
    t0 = 0.0
    args = sys.argv[1:]
    if len(args) >= 2 and args[0] == "--t_min":
        t0 = float(args[1]); args = args[2:]
    for d in args:
        if os.path.exists(os.path.join(d, "params.json")):
            analyze_run(d, t_min_ci=t0)
