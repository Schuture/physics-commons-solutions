"""Aggregate raw PC-002567 runs in one process. For the posted summaries use refit.py."""
import os, sys, json, glob
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from analyze_umbrella_ext import load_umb, solve_wham, extract_obs


def wls_line(x, y, yerr):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    w = 1.0 / np.maximum(np.asarray(yerr, dtype=float), 1e-12) ** 2
    S = np.sum(w); Sx = np.sum(w * x); Sy = np.sum(w * y)
    Sxx = np.sum(w * x * x); Sxy = np.sum(w * x * y)
    det = S * Sxx - Sx * Sx
    if det <= 0:
        return np.nan, np.nan, np.nan, np.nan, np.nan
    intercept = (Sxx * Sy - Sx * Sxy) / det
    slope = (S * Sxy - Sx * Sy) / det
    chi2 = float(np.sum(w * (y - (intercept + slope * x)) ** 2))
    return float(intercept), float(np.sqrt(Sxx / det)), float(slope), float(np.sqrt(S / det)), chi2


def process_one(pref):
    hdr, wins, C, bcnt, obs = load_umb(pref)
    nmin, nmax, L = hdr["nmin"], hdr["nmax"], hdr["L"]
    N = L * L
    beta = 1.0 / hdr["T"]
    mu_ref = hdr["mu_ref"]
    n_occ = np.arange(nmin, nmax + 1, dtype=np.float64)
    log_Z, f, wham_err, ov_mins = solve_wham(C, wins, n_occ, beta, mu_ref, max_iter=3000, tol=1e-10)
    ov_min = int(min(ov_mins)) if ov_mins else 0
    res = extract_obs(log_Z, n_occ, N, beta, mu_ref, obs=obs, cnt_tot=C.sum(axis=0))
    res["wham_err"] = float(wham_err)
    res["ov_min"] = ov_min
    res["swap_min"] = float(min((w["swap_acc"] for w in wins[:-1]), default=1.0))
    res["n_zero_bins"] = int(np.sum(C.sum(axis=0) == 0))
    # Full 10-block jackknife + h1/h2 for every valid run (ov_min >= 50)
    if ov_min >= 50:
        nb = bcnt.shape[0]
        jks = []
        for b in range(nb):
            lZj, _, _, _ = solve_wham(C - bcnt[b], wins, n_occ, beta, mu_ref, max_iter=1500, tol=1e-9)
            jks.append(extract_obs(lZj, n_occ, N, beta, mu_ref))
        for k in ["mu_star", "chi_max", "mu_eq", "dF", "dF_ew", "delta_rho", "U_drho"]:
            vals = np.array([x[k] for x in jks])
            m = vals.mean()
            res[k + "_err"] = float(np.sqrt((nb - 1) / nb * np.sum((vals - m) ** 2)))
        lZ1, _, _, _ = solve_wham(bcnt[:nb // 2].sum(axis=0), wins, n_occ, beta, mu_ref, max_iter=1500, tol=1e-9)
        lZ2, _, _, _ = solve_wham(bcnt[nb // 2:].sum(axis=0), wins, n_occ, beta, mu_ref, max_iter=1500, tol=1e-9)
        r1 = extract_obs(lZ1, n_occ, N, beta, mu_ref)
        r2 = extract_obs(lZ2, n_occ, N, beta, mu_ref)
        res["h1_dF"] = r1["dF"]; res["h2_dF"] = r2["dF"]
    else:
        for k in ["mu_star", "chi_max", "mu_eq", "dF", "dF_ew", "delta_rho", "U_drho"]:
            res[k + "_err"] = None
        res["h1_dF"] = None; res["h2_dF"] = None
    res["hdr"] = hdr
    return os.path.basename(pref), res


def main(data_dir, out_json):
    if os.path.realpath(out_json) == os.path.realpath(os.path.join(os.path.dirname(__file__), "summary_results.json")):
        raise ValueError("Choose a distinct output name to preserve the posted archive.")
    prefixes = sorted(
        f[:-4] for f in glob.glob(os.path.join(data_dir, "*.umb"))
        if os.path.exists(f[:-4] + ".ublk")
    )
    print(f"Processing {len(prefixes)} umbrella prefixes serially...", flush=True)
    out_pairs = list(map(process_one, prefixes))
    rows = {k: v for k, v in out_pairs}
    for name, r in sorted(rows.items()):
        h = r["hdr"]
        flag = "OK" if r["ov_min"] >= 500 else ("LOW_OV" if r["ov_min"] >= 50 else "DISC")
        ce = f"{r['chi_max_err']:.1f}" if r["chi_max_err"] is not None else "n/a"
        de = f"{r['dF_err']:.2f}" if r["dF_err"] is not None else "n/a"
        h12 = f"{r['h1_dF']:.2f}/{r['h2_dF']:.2f}" if r["h1_dF"] is not None else "n/a"
        print(f"{name:<18} [{flag:<6}] p={h['p']:2d} T={h['T']:.5f} L={h['L']:2d} ovM={r['ov_min']:4d} ig={r['int_gaps']:2d} "
              f"mu_eq={r['mu_eq']:8.5f} chi={r['chi_max']:7.1f}±{ce:<4} dF={r['dF']:5.2f}±{de:<4} "
              f"drho={r['delta_rho']:5.3f} Udr={r['U_drho']:5.3f} bups={r.get('bups_hi',np.nan):5.3f} "
              f"Uphi={r.get('U_phi_hi',np.nan):.3f} h1/2={h12}")

    groups = {}
    for name, r in rows.items():
        if r["ov_min"] < 500:
            continue
        key = (r["hdr"]["p"], round(r["hdr"]["T"], 5))
        groups.setdefault(key, []).append((r["hdr"]["L"], name, r))

    fits = {}
    print("\n=== WEIGHTED FITS (ov_min >= 500) ===")
    for (p, T), items in sorted(groups.items()):
        items.sort(key=lambda x: (x[0], x[1]))
        if len({item[0] for item in items}) < 2:
            continue
        Ls = [x[0] for x in items]
        chis = [x[2]["chi_max"] for x in items]
        cerr = [x[2]["chi_max_err"] for x in items]
        dFs = [x[2]["dF"] for x in items]
        dFerr = [x[2]["dF_err"] for x in items]
        a_c, sa_c, alpha, salpha, chi2_c = wls_line(np.log(Ls), np.log(np.maximum(chis, 1e-12)), np.array(cerr) / np.maximum(chis, 1e-12))
        a_f, sa_f, s_f, ss_f, chi2_f = wls_line(Ls, dFs, np.maximum(dFerr, 0.05))
        sub32 = [x for x in items if x[0] >= 32]
        alpha32, salpha32 = np.nan, np.nan
        if len(sub32) >= 3:
            _, _, alpha32, salpha32, _ = wls_line(
                np.log([x[0] for x in sub32]),
                np.log([x[2]["chi_max"] for x in sub32]),
                np.array([x[2]["chi_max_err"] / x[2]["chi_max"] for x in sub32]),
            )
        byL = {}
        for L, nm, rr in items:
            if L not in byL or rr["ov_min"] > byL[L][1]["ov_min"]:
                byL[L] = (nm, rr)
        uL = sorted(byL.keys())
        loc_chi = {f"{uL[i]}->{uL[i+1]}": float(np.log(byL[uL[i+1]][1]["chi_max"] / byL[uL[i]][1]["chi_max"]) / np.log(uL[i+1] / uL[i]))
                   for i in range(len(uL) - 1)}
        # Magnetic susceptibility chi_m_eq slope
        cms = [x[2].get("chi_m_eq", np.nan) for x in items]
        cm_slope = float(np.polyfit(np.log(Ls), np.log(cms), 1)[0]) if np.all(np.isfinite(cms)) else np.nan
        dof = len(items) - 2
        c_dof = chi2_c / dof if dof else np.nan
        f_dof = chi2_f / dof if dof else np.nan
        fits[f"p{p}_T{T:.5f}"] = {
            "p": p, "T": T, "Ls": Ls, "names": [x[1] for x in items],
            "chi_alpha_all": alpha, "chi_alpha_all_err": salpha, "chi_chi2_dof": c_dof,
            "chi_alpha_ge32": alpha32, "chi_alpha_ge32_err": salpha32,
            "chi_local_slopes": loc_chi, "chi_m_slope_ols": cm_slope,
            "dF_intercept": a_f, "dF_intercept_err": sa_f,
            "dF_slope_2bsig": s_f, "dF_slope_err": ss_f, "dF_chi2_dof": f_dof,
        }
        print(f"p={p:2d} T={T:.5f} Ls={Ls}: alpha_all={alpha:.3f}±{salpha:.3f} (c2/d={c_dof:.2f}) "
              f"a>=32={alpha32:.3f}±{salpha32:.3f} chi_m={cm_slope:.2f} | "
              f"dF={a_f:.2f}±{sa_f:.2f}+({s_f:+.4f}±{ss_f:.4f})*L (c2/d={f_dof:.2f}) | loc={ {k:round(v,2) for k,v in loc_chi.items()} }")

    tnr = {}
    for jf in sorted(glob.glob(os.path.join(data_dir, "bis_*.json"))):
        tnr[os.path.basename(jf)[:-5]] = json.load(open(jf))
    def clean(obj):
        if isinstance(obj, float) and not np.isfinite(obj):
            return None
        if isinstance(obj, list):
            return [clean(x) for x in obj]
        if isinstance(obj, dict):
            return {k: clean(v) for k, v in obj.items()}
        return obj

    with open(out_json, "w") as fp:
        json.dump(clean({"mc_runs": rows, "fits": fits, "tnr_bisections": tnr}),
                  fp, indent=2, allow_nan=False)
    print(f"\nWrote {out_json} ({os.path.getsize(out_json)} bytes)")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
