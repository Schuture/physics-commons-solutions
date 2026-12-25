#!/usr/bin/env python3
"""
Post-process submission/PC-004476/data/{exactness,sweeps,convergence}.json
to compute Welch t-tests, parabolic-law T_g estimates (with honest caveats),
speedup ratios (per MC sweep and per wall-clock second), and exact tables.
"""
import json
import math
import os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")


def welch_t(a, b):
    ma, sea, na = a["mean"], a["se"], a["n"]
    mb, seb, nb = b["mean"], b["se"], b["n"]
    se = math.sqrt(sea * sea + seb * seb)
    if se == 0.0:
        return ma - mb, 0.0, 0.0
    return ma - mb, se, (ma - mb) / se


def fit_parabolic(Ts, taus):
    """Fit ln(tau) = c0 + J^2 * (1/T - 1/Tp)^2 = a + b*(1/T) + c*(1/T)^2."""
    x = np.array([1.0 / T for T in Ts], dtype=float)
    y = np.log(np.array(taus, dtype=float))
    if len(x) < 3:
        return None
    coeffs = np.polyfit(x, y, 2)  # c*x^2 + b*x + a
    c, b, a = coeffs
    if c <= 0.0:
        return {"valid": False, "coeffs": [float(c), float(b), float(a)]}
    J = math.sqrt(c)
    x_p = -b / (2.0 * c)
    T_p = 1.0 / x_p if x_p > 0 else float("inf")
    ln_tau_o = a - b * b / (4.0 * c)
    tau_o = math.exp(ln_tau_o)
    # T_g where tau(T_g) / tau_o = 10^12 -> J^2 * (1/T_g - 1/T_p)^2 = 12 ln(10)
    x_g = x_p + math.sqrt(12.0 * math.log(10.0)) / J
    T_g = 1.0 / x_g if x_g > 0 else None
    resid = y - np.polyval(coeffs, x)
    rmse = float(np.sqrt(np.mean(resid ** 2)))
    return {
        "valid": True,
        "J": float(J),
        "T_p": float(T_p),
        "tau_o": float(tau_o),
        "T_g": float(T_g) if T_g is not None else None,
        "rmse_ln": rmse,
        "n_pts": len(x),
        "T_range": [float(min(Ts)), float(max(Ts))],
    }


def main():
    ex = json.load(open(os.path.join(DATA, "exactness.json")))
    sw = json.load(open(os.path.join(DATA, "sweeps.json")))
    cv = json.load(open(os.path.join(DATA, "convergence.json")))

    out = {"exactness_tests": {}, "fits": {}, "speedups": {}, "hot_vs_cold": {}}

    # 1a. Isolated tri_flex z-scores vs exact 3D quadrature
    q = ex["isolated_tri_flex"]["exact_quadrature"]
    iso_tbl = {}
    for m, d in ex["isolated_tri_flex"]["methods"].items():
        z_ra = (d["ra"]["mean"] - q["ra"]) / d["ra"]["se"] if d["ra"]["se"] > 0 else 0.0
        z_rc = (d["rc"]["mean"] - q["rc"]) / d["rc"]["se"] if d["rc"]["se"] > 0 else 0.0
        z_th = (d["th_deg"]["mean"] - q["th_deg"]) / d["th_deg"]["se"] if d["th_deg"]["se"] > 0 else 0.0
        iso_tbl[m] = {"d_ra": d["ra"]["mean"] - q["ra"], "z_ra": z_ra, "d_rc": d["rc"]["mean"] - q["rc"], "z_rc": z_rc, "d_th": d["th_deg"]["mean"] - q["th_deg"], "z_th": z_th, "acc_flip": d["acc_flip"]["mean"]}
    out["exactness_tests"]["isolated_tri_flex"] = iso_tbl

    print("=== ISOLATED tri_flex vs EXACT 3D QUADRATURE ===")
    for m, r in iso_tbl.items():
        print(f"  {m:13s}: d_ra={r['d_ra']:+.6f} (z={r['z_ra']:+.1f})  d_rc={r['d_rc']:+.6f} (z={r['z_rc']:+.1f})  d_th={r['d_th']:+.4f} (z={r['z_th']:+.1f})  af={r['acc_flip']:.4f}")

    # 1b. Dense liquid Welch t-tests vs local
    print("\n=== DENSE LIQUID WELCH t-TESTS vs LOCAL ===")
    for mdl, items in ex["dense_liquid"].items():
        ref = items["local"]
        out["exactness_tests"][mdl] = {}
        for lbl, d in items.items():
            if lbl == "local":
                continue
            du, seu, tu = welch_t(d["u"], ref["u"])
            dp, sep, tp = welch_t(d["P"], ref["P"])
            rec = {"du": du, "du_se": seu, "t_u": tu, "dP": dp, "dP_se": sep, "t_P": tp, "fR": d["fR"]["mean"], "gr_rms": d["gr_rms_diff"]}
            if mdl == "tri_flex":
                dra, sera, tra = welch_t(d["ra"], ref["ra"])
                drc, serc, trc = welch_t(d["rc"], ref["rc"])
                rec.update({"dra": dra, "dra_se": sera, "t_ra": tra, "drc": drc, "drc_se": serc, "t_rc": trc})
            out["exactness_tests"][mdl][lbl] = rec
            extra = f"  dra={rec['dra']:+.5f} (t={rec['t_ra']:+.2f}) drc={rec['drc']:+.5f} (t={rec['t_rc']:+.2f})" if mdl == "tri_flex" else ""
            print(f"  {mdl:8s} {lbl:12s}: du={du:+.5f}+-{seu:.5f} (t={tu:+.2f})  dP={dp:+.3f}+-{sep:.3f} (t={tp:+.2f})  fR={rec['fR']:.4f}  gr_rms={rec['gr_rms']:.4f}{extra}")

    # 2. Speedups and parabolic fits
    print("\n=== SPEEDUPS & PARABOLIC LAW FITS ===")
    for mdl, flip_name in [("tetra", "A4"), ("diatomic", "flip"), ("tri_flex", "affine")]:
        rows = sw[mdl]
        loc_map = {r["T"]: r for r in rows if r["method"] == "local"}
        flp_map = {r["T"]: r for r in rows if r["method"] == flip_name}
        sp_list = []
        for T in sorted(loc_map.keys(), reverse=True):
            if T not in flp_map:
                continue
            rl, rf = loc_map[T], flp_map[T]
            sp = {}
            for k, ck in [("tau_a", "any_cens_a"), ("tau_cm", "any_cens_cm"), ("tau_c1", "any_cens_c1"), ("tau_c2", "any_cens_c2")]:
                ratio = rl[k]["mean"] / rf[k]["mean"] if rf[k]["mean"] > 0 else float("nan")
                sp[k] = {"loc": rl[k]["mean"], "loc_cens": rl[ck], "flp": rf[k]["mean"], "flp_cens": rf[ck], "ratio": ratio}
            wall_ratio = (rl["wall_prod"]["mean"] / rl["prod"]) / (rf["wall_prod"]["mean"] / rf["prod"])
            sp_list.append({"T": T, "wall_per_sweep_ratio": wall_ratio, "u_loc": rl["u"]["mean"], "u_flp": rf["u"]["mean"], "P_loc": rl["P"]["mean"], "P_flp": rf["P"]["mean"], "af": rf["acc_flip"]["mean"], **sp})
            print(f"  [{mdl:8s}] T={T:.2f}: u={rl['u']['mean']:.3f}/{rf['u']['mean']:.3f} P={rl['P']['mean']:.2f}/{rf['P']['mean']:.2f} "
                  f"af={rf['acc_flip']['mean']:.4f}  ta={rl['tau_a']['mean']:.0f}{'*' if rl['any_cens_a'] else ''}/{rf['tau_a']['mean']:.0f}{'*' if rf['any_cens_a'] else ''} ({sp['tau_a']['ratio']:.2f}x)  "
                  f"tcm={rl['tau_cm']['mean']:.0f}{'*' if rl['any_cens_cm'] else ''}/{rf['tau_cm']['mean']:.0f}{'*' if rf['any_cens_cm'] else ''} ({sp['tau_cm']['ratio']:.2f}x)  "
                  f"tc2={rl['tau_c2']['mean']:.0f}{'*' if rl['any_cens_c2'] else ''}/{rf['tau_c2']['mean']:.0f}{'*' if rf['any_cens_c2'] else ''} ({sp['tau_c2']['ratio']:.2f}x)")
        out["speedups"][mdl] = sp_list

        # Parabolic fits on uncensored points for tau_a and tau_cm
        out["fits"][mdl] = {}
        for mname, mp in [("local", loc_map), (flip_name, flp_map)]:
            for k, ck in [("tau_a", "any_cens_a"), ("tau_cm", "any_cens_cm"), ("tau_c2", "any_cens_c2")]:
                pts = [(T, r[k]["mean"]) for T, r in sorted(mp.items()) if not r[ck]]
                if len(pts) >= 3:
                    fit = fit_parabolic([x[0] for x in pts], [x[1] for x in pts])
                    out["fits"][mdl][f"{mname}_{k}"] = fit
                    if fit and fit["valid"]:
                        tgs = f"{fit['T_g']:.3f}" if fit["T_g"] is not None else "None"
                        print(f"    FIT {mdl} {mname} {k}: n={fit['n_pts']} T={fit['T_range']} J={fit['J']:.2f} Tp={fit['T_p']:.2f} tau_o={fit['tau_o']:.1f} Tg={tgs} rmse={fit['rmse_ln']:.3f}")

    # 3. Hot vs cold summary
    print("\n=== HOT vs COLD REPLICA EQUILIBRATION (tetra T=1.1) ===")
    hvc = cv["hot_vs_cold_tetra"]
    for k in ["hot_local", "cold_local", "hot_A4", "cold_A4"]:
        r = hvc[k]
        print(f"  {k:12s}: u_early={r['u_early']:.4f} -> u_late={r['u_late']:.4f}+-{r['u_late_se']:.4f} P={r['P']:.2f} fR={r['fR']:.4f} af={r['acc_flip']:.4f} tau_a={r['tau_a']:.0f}{'*' if r['cens_a'] else ''} end_cm={r['end_cm']:.3f} end_c2={r['end_c2']:.3f}")
    d_loc = hvc["hot_local"]["u_late"] - hvc["cold_local"]["u_late"]
    se_loc = math.sqrt(hvc["hot_local"]["u_late_se"] ** 2 + hvc["cold_local"]["u_late_se"] ** 2)
    d_a4 = hvc["hot_A4"]["u_late"] - hvc["cold_A4"]["u_late"]
    se_a4 = math.sqrt(hvc["hot_A4"]["u_late_se"] ** 2 + hvc["cold_A4"]["u_late_se"] ** 2)
    print(f"  GAP local: {d_loc:+.5f}+-{se_loc:.5f} (t={d_loc/se_loc:+.2f}) | GAP A4: {d_a4:+.5f}+-{se_a4:.5f} (t={d_a4/se_a4:+.2f})")
    out["hot_vs_cold"] = {"gap_local": d_loc, "se_local": se_loc, "t_local": d_loc / se_loc, "gap_A4": d_a4, "se_A4": se_a4, "t_A4": d_a4 / se_a4}

    with open(os.path.join(DATA, "analysis.json"), "w") as f:
        json.dump(out, f, indent=2)
    print("\nWrote data/analysis.json")


if __name__ == "__main__":
    main()
