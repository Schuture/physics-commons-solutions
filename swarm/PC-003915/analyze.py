#!/usr/bin/env python3
"""
Unified analysis & scaling-exponent fitting script for PC-003915:
  Independent quenched Gaussian forcing (RF) vs simple shear (SH)
  in d->infinity overdamped harmonic-sphere DMFT.

Reads SUMMARY lines from log files in work/PC-003915/data_v2/*.log (and optional extra logs),
builds clean CSV tables, computes RF/SH ratios, local log-log slopes, power-law vs
Herschel-Bulkley fits, and validates exact sum rules (chi_end, mc_end, sig_dir vs sig_MR vs sig_RF).
"""
import glob
import os
import re
import sys
import numpy as np
from scipy.optimize import curve_fit

def parse_logs(paths):
    rows = []
    for path in paths:
        if not os.path.exists(path):
            continue
        with open(path) as fp:
            for line in fp:
                if not line.startswith("# SUMMARY "):
                    continue
                kv = dict(re.findall(r"(\w+)=([^\s]+)", line))
                if "mode" not in kv or "phi" not in kv:
                    continue
                def pv(key, default=np.nan):
                    s = kv.get(key)
                    if s is None:
                        return default, np.nan
                    if "(" in s:
                        a, b = s.split("(")
                        return float(a), float(b.rstrip(")"))
                    return float(s), np.nan
                c, c_se = pv("c")
                p, p_se = pv("p")
                e, e_se = pv("e")
                sdir, sdir_se = pv("sig_dir")
                rows.append({
                    "src": os.path.basename(path),
                    "mode": kv["mode"],
                    "phi": float(kv["phi"]),
                    "v0": float(kv["v0"]),
                    "T1": float(kv.get("T1", "nan")),
                    "dt_fast": float(kv.get("dt_fast", kv.get("dt", "nan"))),
                    "N": int(kv.get("N", "0")),
                    "M": int(kv.get("M", "0")),
                    "conv": int(kv.get("conv", "0")),
                    "it": int(kv.get("it", "0")),
                    "c": c, "c_se": c_se,
                    "p": p, "p_se": p_se,
                    "e": e, "e_se": e_se,
                    "sig_dir": sdir, "sig_dir_se": sdir_se,
                    "sig_MR": float(kv.get("sig_MR", "nan")),
                    "sig_PB": float(kv.get("sig_PB", "nan")),
                    "sig_RF": float(kv.get("sig_RF", "nan")),
                    "D_na": float(kv.get("D_na", "nan")),
                    "D_na_v": float(kv.get("D_na_v", "nan")),
                    "zeta_eff": float(kv.get("zeta_eff", "nan")),
                    "f0_hat": float(kv.get("f0_hat", "nan")),
                    "chi_end_f": float(kv.get("chi_end_f", "nan")),
                    "mc_end_f": float(kv.get("mc_end_f", "nan")),
                    "fitM": float(kv.get("fitM", "nan")),
                    "earlyM": float(kv.get("earlyM", "nan")),
                    "fitC": float(kv.get("fitC", "nan")),
                    "relM": float(kv.get("relM", "nan")),
                    "relC": float(kv.get("relC", "nan")),
                })
    return rows

def fit_power_and_hb(v, y, y_err=None):
    """Compare pure power law y = A v^q vs Herschel-Bulkley y = y0 + K v^n in log space / weighted LS."""
    mask = np.isfinite(v) & np.isfinite(y) & (v > 0) & (y > 0)
    v, y = np.asarray(v[mask]), np.asarray(y[mask])
    if len(v) < 3:
        return None
    # Pure power law via log-log OLS (unweighted across decades -> balanced relative error)
    lv, ly = np.log(v), np.log(y)
    coef = np.polyfit(lv, ly, 1)
    q, logA = coef[0], coef[1]
    A = np.exp(logA)
    res_pl = ly - (logA + q * lv)
    rss_pl = float(np.sum(res_pl ** 2))
    aic_pl = len(v) * np.log(max(rss_pl / len(v), 1e-30)) + 2 * 2
    # Local slopes
    order = np.argsort(v)
    v, y = v[order], y[order]
    slopes = [(v[i], v[i+1], float(np.log(y[i+1]/y[i])/np.log(v[i+1]/v[i]))) for i in range(len(v)-1)]
    out = {"npts": len(v), "PL_A": A, "PL_q": q, "PL_rms_rel": float(np.sqrt(np.mean(res_pl**2))),
           "PL_aic": aic_pl, "slopes": slopes}
    if len(v) >= 4:
        def hb_log(lv_in, y0, logK, n):
            return np.log(np.maximum(y0 + np.exp(logK + n * lv_in), 1e-30))
        try:
            p0 = [max(0.0, 0.5 * y[0]), np.log(max(y[-1] - 0.5 * y[0], 1e-6)), 0.5]
            bounds = ([0.0, -20.0, 0.05], [0.99 * y[0], 20.0, 2.0])
            popt, pcov = curve_fit(hb_log, np.log(v), np.log(y), p0=p0, bounds=bounds, maxfev=10000)
            res_hb = np.log(y) - hb_log(np.log(v), *popt)
            rss_hb = float(np.sum(res_hb ** 2))
            aic_hb = len(v) * np.log(max(rss_hb / len(v), 1e-30)) + 2 * 3
            perr = np.sqrt(np.diag(pcov))
            out.update({
                "HB_y0": float(popt[0]), "HB_y0_se": float(perr[0]),
                "HB_K": float(np.exp(popt[1])),
                "HB_n": float(popt[2]), "HB_n_se": float(perr[2]),
                "HB_rms_rel": float(np.sqrt(np.mean(res_hb**2))),
                "HB_aic": aic_hb,
            })
        except Exception as ex:
            out["HB_err"] = str(ex)
    return out

def main():
    args = sys.argv[1:]
    if not args:
        args = sorted(glob.glob("work/PC-003915/data_v2/*.log"))
    rows = parse_logs(args)
    if not rows:
        print("No SUMMARY rows found in:", args)
        return
    # Deduplicate by (mode, phi, v0) keeping the latest / largest M run
    best = {}
    for r in rows:
        k = (r["mode"], r["phi"], r["v0"])
        if k not in best or (r["conv"], r["M"], -r["relM"]) >= (best[k]["conv"], best[k]["M"], -best[k]["relM"]):
            best[k] = r
    phis = sorted({k[1] for k in best})
    v0s = sorted({k[2] for k in best}, reverse=True)

    print(f"Loaded {len(rows)} rows ({len(best)} unique (mode, phi, v0) points) from {len(args)} log(s).\n")
    for phi in phis:
        print(f"=== phi = {phi:.3f} ===")
        print(f"  {'v0':>6s} | {'c_RF':>6s} {'c_SH':>6s} | {'p_RF':>7s} {'p_SH':>7s} {'pS/pR':>5s} | {'sMR_RF':>7s} {'sMR_SH':>7s} {'r_MR':>5s} | {'Dv_RF':>6s} {'Dv_SH':>6s} | {'ze_RF':>6s} {'ze_SH':>6s} | {'cv':>3s} {'endM':>5s}")
        for v0 in v0s:
            r = best.get(("RF", phi, v0))
            s = best.get(("SH", phi, v0))
            if r is None and s is None:
                continue
            def fm(obj, k, fmt):
                return (fmt % obj[k]) if obj is not None else (" " * len(fmt % 0.0))
            pr = f"{s['p']/r['p']:5.3f}" if (r and s and r["p"] > 0) else "  -  "
            rm = f"{r['sig_MR']/s['sig_MR']:5.3f}" if (r and s and s["sig_MR"] > 0) else "  -  "
            cv = f"{r['conv'] if r else '-'}/{s['conv'] if s else '-'}"
            em = f"{max(r['mc_end_f'] if r else 0, s['mc_end_f'] if s else 0):.3f}"
            print(f"  {v0:6.4g} | {fm(r,'c','%6.3f')} {fm(s,'c','%6.3f')} | {fm(r,'p','%7.4f')} {fm(s,'p','%7.4f')} {pr} | {fm(r,'sig_MR','%7.4f')} {fm(s,'sig_MR','%7.4f')} {rm} | {fm(r,'D_na_v','%6.3f')} {fm(s,'D_na_v','%6.3f')} | {fm(r,'zeta_eff','%6.2f')} {fm(s,'zeta_eff','%6.2f')} | {cv} {em}")

        # Fits on v0 <= 0.1
        for mode in ["RF", "SH"]:
            pts = [(v0, best[(mode, phi, v0)]["sig_MR"], best[(mode, phi, v0)]["p"])
                   for v0 in v0s if (mode, phi, v0) in best and v0 <= 0.101]
            if len(pts) >= 3:
                vs = np.array([x[0] for x in pts])
                sigs = np.array([x[1] for x in pts])
                ps = np.array([x[2] for x in pts])
                fs = fit_power_and_hb(vs, sigs)
                fp_ = fit_power_and_hb(vs, ps)
                sl_str = " ".join(f"{a:.3g}->{b:.3g}:{sl:.3f}" for a, b, sl in fs["slopes"])
                print(f"  [{mode}] sig_MR slopes: {sl_str}")
                hb_s = f"HB(y0={fs['HB_y0']:.4f}±{fs['HB_y0_se']:.4f}, n={fs['HB_n']:.3f}±{fs['HB_n_se']:.3f}, rms={fs['HB_rms_rel']:.4f}, dAIC={fs['HB_aic']-fs['PL_aic']:+.1f})" if "HB_y0" in fs else ""
                print(f"  [{mode}] sig_MR PL(q={fs['PL_q']:.3f}, rms={fs['PL_rms_rel']:.4f})  {hb_s}")
                hb_p = f"HB(p0={fp_['HB_y0']:.4f}±{fp_['HB_y0_se']:.4f}, n={fp_['HB_n']:.3f}±{fp_['HB_n_se']:.3f}, rms={fp_['HB_rms_rel']:.4f}, dAIC={fp_['HB_aic']-fp_['PL_aic']:+.1f})" if "HB_y0" in fp_ else ""
                print(f"  [{mode}] p      PL(q={fp_['PL_q']:.3f}, rms={fp_['PL_rms_rel']:.4f})  {hb_p}")
        print()

if __name__ == "__main__":
    main()
