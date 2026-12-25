"""Stage 4: Rigorous quantitative comparison of bare Delta E, harmonic TST Delta F_harm(T),
and anharmonic finite-T free-energy barriers Delta F_anh(T) against measured E_a(T)
(both equilibrium tau_alpha(T) and reheating tau(T->T')).

Produces summary JSON, tables, and publication-quality matplotlib figures in submission/PC-013139/data/.
"""
import argparse
import glob
import json
import os
import numpy as np
from scipy.optimize import minimize
from scipy.stats import pearsonr, spearmanr

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(_DIR, "data")


def fit_reheating(reheat_path, t_min_prime=None, t_max_prime=None, use_half=False):
    """Fit tau(T_par -> T') = t_0 * exp(E_a(T_par) / T') both with free t_0(T) and shared global t_0."""
    with open(reheat_path) as f:
        rows = json.load(f)
    key = "tau_half_Qavg" if use_half else "tau_1e_Qavg"
    valid = [r for r in rows if np.isfinite(r[key]) and r[key] > 0]
    if t_min_prime is not None:
        valid = [r for r in valid if r["T_prime"] >= t_min_prime - 1e-9]
    if t_max_prime is not None:
        valid = [r for r in valid if r["T_prime"] <= t_max_prime + 1e-9]
    T_pars = sorted(set(r["T_par"] for r in valid))

    # Free per-T fit
    per_T = {}
    log_t0_list = []
    for tp in T_pars:
        sub = [r for r in valid if abs(r["T_par"] - tp) < 1e-6]
        if len(sub) < 2:
            continue
        x = np.array([1.0 / r["T_prime"] for r in sub])
        y = np.array([np.log(r[key]) for r in sub])
        slope, intercept = np.polyfit(x, y, 1)
        resid = y - (intercept + slope * x)
        se_int = float(np.sqrt(np.sum(resid ** 2) / max(1, len(x) - 2) * (1.0 / len(x) + np.mean(x) ** 2 / max(1e-12, np.sum((x - np.mean(x)) ** 2))))) if len(x) > 2 else float("nan")
        se_sl = float(np.sqrt(np.sum(resid ** 2) / max(1, len(x) - 2) / max(1e-12, np.sum((x - np.mean(x)) ** 2)))) if len(x) > 2 else float("nan")
        per_T[f"{tp:.2f}"] = {
            "T": tp, "E_a_free": float(slope), "E_a_se": se_sl,
            "log_t0_free": float(intercept), "t0_free": float(np.exp(intercept)), "log_t0_se": se_int,
            "n_pts": len(sub), "rms_resid": float(np.sqrt(np.mean(resid ** 2))),
        }
        log_t0_list.append(intercept)

    # Joint fit with single shared log_t0: y_ij = log_t0 + E_a(T_i) / T'_j
    fit_Ts = sorted(float(k) for k in per_T.keys())
    if not fit_Ts:
        return {"per_T": {}, "shared_log_t0": float("nan"), "shared_t0": float("nan"), "shared_E_a": {}}
    t_idx = {tp: i for i, tp in enumerate(fit_Ts)}
    X_rows, y_vec = [], []
    for r in valid:
        if r["T_par"] not in t_idx:
            continue
        row = np.zeros(1 + len(fit_Ts))
        row[0] = 1.0
        row[1 + t_idx[r["T_par"]]] = 1.0 / r["T_prime"]
        X_rows.append(row)
        y_vec.append(np.log(r[key]))
    X = np.array(X_rows)
    y = np.array(y_vec)
    theta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ theta
    dof = max(1, len(y) - X.shape[1])
    s2 = float(np.sum(resid ** 2) / dof)
    cov = s2 * np.linalg.pinv(X.T @ X)
    se = np.sqrt(np.maximum(0.0, np.diag(cov)))
    shared_log_t0 = float(theta[0])
    shared_log_t0_se = float(se[0])
    shared_Ea = {}
    for tp, i in t_idx.items():
        shared_Ea[f"{tp:.2f}"] = {
            "T": tp, "E_a": float(theta[1 + i]), "E_a_se": float(se[1 + i]),
            "E_a_fixed_t0_from_free_mean": float(per_T[f"{tp:.2f}"]["E_a_free"]),
        }
    return {
        "per_T": per_T,
        "shared_log_t0": shared_log_t0,
        "shared_log_t0_se": shared_log_t0_se,
        "shared_t0": float(np.exp(shared_log_t0)),
        "shared_E_a": shared_Ea,
        "rms_resid": float(np.sqrt(np.mean(resid ** 2))),
        "log_t0_free_mean": float(np.mean(log_t0_list)),
        "log_t0_free_std": float(np.std(log_t0_list, ddof=1)) if len(log_t0_list) > 1 else 0.0,
    }


def quantile_shift_spectrum(recs_by_T, field, T_ref=0.50, qs=(0.15, 0.25, 0.35, 0.50)):
    """Extract shift E_g(T) - E_g(T_ref) using:
    (1) fixed cumulative quantiles (checking rigidity of shift across q!)
    (2) global cumulative curve collapse minimizing variance across T.
    """
    Ts = sorted(recs_by_T.keys())
    if T_ref not in recs_by_T:
        T_ref = min(Ts, key=lambda t: abs(t - T_ref))
    vals_by_T = {T: np.sort(np.array([r[field] for r in recs_by_T[T] if np.isfinite(r[field])])) for T in Ts}
    # Normalize CDF by total count per config? Wait: since ASEER samples fixed max_pairs,
    # compare both raw cumulative CDF (fractional q) AND count-per-particle CDF (if n_elem varies)!
    out_q = {}
    for q in qs:
        ref_val = float(np.quantile(vals_by_T[T_ref], q))
        out_q[f"{q:.2f}"] = {f"{T:.2f}": float(np.quantile(vals_by_T[T], q) - ref_val) for T in Ts}

    # Master-curve collapse on F(x) = q in [0.08, 0.65] (low-barrier tail, avoiding top sampling cutoff)
    qgrid = np.linspace(0.08, 0.65, 60)
    Qmat = np.array([np.quantile(vals_by_T[T], qgrid) for T in Ts])
    iref = Ts.index(T_ref)
    # Shift delta[i] = mean_q (Qmat[i, q] - Qmat[iref, q]) (exact least-squares shift!)
    shifts = np.mean(Qmat - Qmat[iref:iref + 1, :], axis=1)
    # Measure non-rigid stretching/shape residual: RMS of (Qmat[i] - shift[i] - Qmat[iref])
    resid_rms = np.sqrt(np.mean((Qmat - shifts[:, None] - Qmat[iref:iref + 1, :]) ** 2, axis=1))
    # Also compute slope d(Q_T)/d(Q_ref) to detect stretching/compression (e.g. Meyer-Neldel 1 - alpha_MN * T!)
    slopes = []
    qref = Qmat[iref]
    qref_c = qref - np.mean(qref)
    for i in range(len(Ts)):
        qi = Qmat[i] - np.mean(Qmat[i])
        slopes.append(float(np.dot(qi, qref_c) / max(1e-12, np.dot(qref_c, qref_c))))

    # Bootstrap over configs (seeds) for SE of shifts
    shifts_se = {}
    rng = np.random.default_rng(42)
    for i, T in enumerate(Ts):
        if T == T_ref:
            shifts_se[f"{T:.2f}"] = 0.0
            continue
        seeds_T = sorted(set(r["seed"] for r in recs_by_T[T]))
        seeds_R = sorted(set(r["seed"] for r in recs_by_T[T_ref]))
        if len(seeds_T) < 2 or len(seeds_R) < 2:
            shifts_se[f"{T:.2f}"] = float("nan")
            continue
        boot = []
        by_sd_T = {sd: np.array([r[field] for r in recs_by_T[T] if r["seed"] == sd and np.isfinite(r[field])]) for sd in seeds_T}
        by_sd_R = {sd: np.array([r[field] for r in recs_by_T[T_ref] if r["seed"] == sd and np.isfinite(r[field])]) for sd in seeds_R}
        for _ in range(300):
            sT = rng.choice(seeds_T, size=len(seeds_T), replace=True)
            sR = rng.choice(seeds_R, size=len(seeds_R), replace=True)
            vT = np.concatenate([by_sd_T[s] for s in sT])
            vR = np.concatenate([by_sd_R[s] for s in sR])
            boot.append(float(np.mean(np.quantile(vT, qgrid) - np.quantile(vR, qgrid))))
        shifts_se[f"{T:.2f}"] = float(np.std(boot, ddof=1))

    return {
        "T_ref": T_ref,
        "shifts": {f"{T:.2f}": float(shifts[i]) for i, T in enumerate(Ts)},
        "shifts_se": shifts_se,
        "collapse_rms": {f"{T:.2f}": float(resid_rms[i]) for i, T in enumerate(Ts)},
        "shape_slope_vs_ref": {f"{T:.2f}": float(slopes[i]) for i, T in enumerate(Ts)},
        "quantile_shifts": out_q,
        "n_exc": {f"{T:.2f}": int(len(vals_by_T[T])) for T in Ts},
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--N", type=int, default=500)
    ap.add_argument("--exc_file", type=str, default="")
    ap.add_argument("--md_file", type=str, default="")
    ap.add_argument("--reheat_file", type=str, default="")
    ap.add_argument("--anh_file", type=str, default="")
    ap.add_argument("--T_ref", type=float, default=0.50)
    ap.add_argument("--out", type=str, default="analysis_N500.json")
    args = ap.parse_args()

    out = {"N": args.N, "T_ref": args.T_ref}
    md_path = args.md_file or os.path.join(DATA_DIR, f"md_eq_N{args.N}.json")
    reh_path = args.reheat_file or os.path.join(DATA_DIR, f"reheat_N{args.N}.json")
    exc_path = args.exc_file or os.path.join(DATA_DIR, f"excitations_N{args.N}.json")
    anh_path = args.anh_file or (os.path.join(DATA_DIR, f"anharmonic_N{args.N}.json"))

    log_t0_use = None
    if os.path.exists(reh_path):
        reh = fit_reheating(reh_path)
        reh_half = fit_reheating(reh_path, use_half=True)
        out["reheat"] = reh
        out["reheat_half"] = {"shared_log_t0": reh_half["shared_log_t0"], "shared_E_a": reh_half["shared_E_a"]}
        log_t0_use = reh["shared_log_t0"]
        print(f"=== Reheating N={args.N}: shared log_t0 = {log_t0_use:.3f} ± {reh['shared_log_t0_se']:.3f} (t0={np.exp(log_t0_use):.3e}) ===")
        for k, v in sorted(reh["shared_E_a"].items(), reverse=True):
            pf = reh["per_T"][k]
            print(f"  T={k}: Ea_shared={v['E_a']:.3f}±{v['E_a_se']:.3f} | Ea_free={pf['E_a_free']:.3f} log_t0_free={pf['log_t0_free']:.2f} rms={pf['rms_resid']:.3f}")

    if os.path.exists(md_path):
        with open(md_path) as f:
            md = json.load(f)
        out["md_eq"] = {}
        for k, v in sorted(md.items(), key=lambda kv: float(kv[0]), reverse=True):
            T = v["T"]
            tau = v["tau_from_Qavg"]
            ea_eq = float(T * (np.log(tau) - log_t0_use)) if (log_t0_use is not None and np.isfinite(tau) and tau > 0) else float("nan")
            out["md_eq"][k] = {"T": T, "tau": tau, "tau_log_se": v["tau_log_se"], "E_a_eq": ea_eq, "n_rel": v["n_relaxed"], "n_seeds": v["n_seeds"]}
            print(f"  EQ MD T={k}: tau={tau:.2f}, E_a_eq={ea_eq:.3f}")

    if os.path.exists(exc_path):
        with open(exc_path) as f:
            exc_data = json.load(f)
        recs = exc_data["records"]
        recs_by_T = {}
        for r in recs:
            recs_by_T.setdefault(r["T"], []).append(r)
        Ts = sorted(recs_by_T.keys())
        # Compute harmonic barrier Delta F_harm(T) = dE_f - T*(log_nu_eff + log_t0)
        # AND t0-aligned version using nu_ref = median(nu_eff(T_ref))!
        log_nu_ref = float(np.median([r["log_nu_eff"] for r in recs_by_T[min(Ts, key=lambda t: abs(t - args.T_ref))]]))
        if log_t0_use is None:
            log_t0_use = -log_nu_ref
        for r in recs:
            r["dF_harm_t0"] = r["dE_f"] - r["T"] * (r["log_nu_eff"] + log_t0_use)
            r["dF_harm_aligned"] = r["dE_f"] - r["T"] * (r["log_nu_eff"] - log_nu_ref)
            r["dF_harm_loc"] = (r["dE_f"] - r["T"] * (r["log_nu_loc"] + log_t0_use)) if np.isfinite(r["log_nu_loc"]) else float("nan")

        # Entropy statistics & Meyer-Neldel slope d(log_nu_eff)/dE per T
        ent_stats = {}
        print(f"\n=== Vibrational Entropy & Meyer-Neldel N={args.N} (log_nu_ref={log_nu_ref:.3f}, -log_t0={-log_t0_use:.3f}) ===")
        for T in sorted(Ts, reverse=True):
            sub = recs_by_T[T]
            dEs = np.array([r["dE_f"] for r in sub])
            lns = np.array([r["log_nu_eff"] for r in sub])
            lns_loc = np.array([r["log_nu_loc"] for r in sub if np.isfinite(r["log_nu_loc"])])
            dbe = np.array([r["db_err"] for r in sub if np.isfinite(r["db_err"])])
            slope_mn, int_mn = np.polyfit(dEs, lns, 1)
            r_mn, p_mn = pearsonr(dEs, lns)
            # Also low-energy subset (below median)
            low_m = dEs <= np.median(dEs)
            lns_low = lns[low_m]
            ent_stats[f"{T:.2f}"] = {
                "n": len(sub),
                "dE_med": float(np.median(dEs)),
                "log_nu_mean": float(np.mean(lns)),
                "log_nu_std": float(np.std(lns, ddof=1)),
                "log_nu_med": float(np.median(lns)),
                "log_nu_low_mean": float(np.mean(lns_low)),
                "log_nu_loc_med": float(np.median(lns_loc)) if len(lns_loc) else float("nan"),
                "dS_vib_t0_mean": float(np.mean(lns) + log_t0_use),
                "alpha_MN": float(slope_mn),
                "r_MN": float(r_mn),
                "p_MN": float(p_mn),
                "db_err_max": float(np.max(dbe)) if len(dbe) else float("nan"),
                "db_err_med": float(np.median(dbe)) if len(dbe) else float("nan"),
                "n_string_frac": float(np.mean([r["n_p"] >= 1 for r in sub])),
                "V_pr_med": float(np.median([r["V_pr"] for r in sub])),
                "lam_min_IS_med": float(np.median([s["lam_min0"] for s in exc_data["summaries"] if abs(s["T"] - T) < 1e-6])),
            }
            es = ent_stats[f"{T:.2f}"]
            print(f"  T={T:.2f} (n={es['n']}): dE_med={es['dE_med']:.2f} logNu={es['log_nu_mean']:.3f}±{es['log_nu_std']:.2f} "
                  f"loc={es['log_nu_loc_med']:.3f} dS(t0)={es['dS_vib_t0_mean']:+.2f} "
                  f"a_MN={es['alpha_MN']:.3f} (r={es['r_MN']:.3f}) db_max={es['db_err_max']:.1e}")

        out["entropy_stats"] = ent_stats
        out["log_nu_ref"] = log_nu_ref
        out["bare_spectrum"] = quantile_shift_spectrum(recs_by_T, "dE_f", args.T_ref)
        out["harm_t0_spectrum"] = quantile_shift_spectrum(recs_by_T, "dF_harm_t0", args.T_ref)
        out["harm_aligned_spectrum"] = quantile_shift_spectrum(recs_by_T, "dF_harm_aligned", args.T_ref)
        out["harm_loc_spectrum"] = quantile_shift_spectrum(recs_by_T, "dF_harm_loc", args.T_ref)

        # Print direct comparison table vs E_a(T)
        ref_k = f"{out['bare_spectrum']['T_ref']:.2f}"
        print(f"\n=== Parameter-free Shift Comparison (ref T={ref_k}) ===")
        print(f"{'T':>5} {'dEa_eq':>8} {'dEa_reh':>8} {'dEg_bare':>14} {'dEg_h(t0)':>14} {'dEg_h(al)':>14} {'shape_b':>7} {'shape_h':>7}")
        ea_eq_ref = out.get("md_eq", {}).get(ref_k, {}).get("E_a_eq", float("nan"))
        ea_rh_ref = out.get("reheat", {}).get("shared_E_a", {}).get(ref_k, {}).get("E_a", float("nan"))
        for T in sorted(Ts, reverse=True):
            tk = f"{T:.2f}"
            de_eq = out.get("md_eq", {}).get(tk, {}).get("E_a_eq", float("nan")) - ea_eq_ref
            de_rh = out.get("reheat", {}).get("shared_E_a", {}).get(tk, {}).get("E_a", float("nan")) - ea_rh_ref
            gb = out["bare_spectrum"]["shifts"][tk]; gbe = out["bare_spectrum"]["shifts_se"][tk]
            gh = out["harm_t0_spectrum"]["shifts"][tk]; ghe = out["harm_t0_spectrum"]["shifts_se"][tk]
            ga = out["harm_aligned_spectrum"]["shifts"][tk]; gae = out["harm_aligned_spectrum"]["shifts_se"][tk]
            sb = out["bare_spectrum"]["shape_slope_vs_ref"][tk]
            sh = out["harm_t0_spectrum"]["shape_slope_vs_ref"][tk]
            print(f"{T:5.2f} {de_eq:+8.3f} {de_rh:+8.3f} {gb:+7.3f}±{gbe:.3f} {gh:+7.3f}±{ghe:.3f} {ga:+7.3f}±{gae:.3f} {sb:7.3f} {sh:7.3f}")

    if os.path.exists(anh_path):
        with open(anh_path) as f:
            anh = json.load(f)
        out["anharmonic_summary"] = anh
        print(f"\n=== Anharmonic US+WHAM summary ({len(anh)} runs) ===")
        for tp in sorted(set(r["T_par"] for r in anh), reverse=True):
            sub = [r for r in anh if abs(r["T_par"] - tp) < 1e-6 and abs(r["T_meas"] - tp) < 1e-3 and r["cv_mode"] == 0 and np.isfinite(r["delta_F_anh"])]
            if sub:
                vals = np.array([r["delta_F_anh"] for r in sub])
                kbc = np.array([r["kappa_bc"] for r in sub if np.isfinite(r["kappa_bc"])])
                print(f"  T={tp:.2f} (n={len(sub)}): delta_F_anh mean={np.mean(vals):+.3f}±{np.std(vals, ddof=1)/np.sqrt(len(vals)):.3f} med={np.median(vals):+.3f}"
                      + (f" kappa_BC={np.mean(kbc):.3f}" if len(kbc) else ""))

    out_path = os.path.join(DATA_DIR, args.out)
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved analysis to {out_path}")


if __name__ == "__main__":
    main()
