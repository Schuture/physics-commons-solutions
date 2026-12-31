#!/usr/bin/env python3
"""Aggregate all PC-001880 CSVs, certificate JSONs, and FCC benchmarks into summary.json."""
import csv, json, math, os
import numpy as np
from scipy.stats import linregress

def load_csv(path):
    rows = []
    with open(path) as f:
        for row in csv.DictReader(f):
            rows.append({k: float(v) for k, v in row.items()})
    return rows

def last_phi_cdr(path):
    if not os.path.exists(path):
        return None
    rows = load_csv(path)
    return rows[-1] if rows else None

def fit_sj_slope(path, phi0, phi_min=0.0):
    if not os.path.exists(path):
        return None
    rows = [x for x in load_csv(path) if x["jammed"] == 1 and x["gamma_j"] != 0.0 and x["phi"] >= phi_min]
    if len(rows) < 2:
        return None
    ph = np.array([x["phi"] for x in rows])
    dphi = phi0 - ph
    gam = np.array([abs(x["gamma_j"]) for x in rows])
    res_d = linregress(dphi, gam)
    res_p = linregress(ph, gam)
    pred = res_p.intercept + res_p.slope * ph
    rmse = float(np.sqrt(np.mean((gam - pred) ** 2)))
    phi0_lin = float(-res_p.intercept / res_p.slope)
    s0 = float(np.sum(dphi * gam) / np.sum(dphi * dphi))
    return {
        "n_pts": len(rows),
        "phi_range": [float(ph.min()), float(ph.max())],
        "gamma_range": [float(gam.min()), float(gam.max())],
        "intercept_phi": float(res_p.intercept),
        "slope_dgamma_dphi": float(res_p.slope),
        "dilatancy_free": float(-1.0 / res_p.slope),
        "phi0_lin": phi0_lin,
        "rmse": rmse,
        "slope_free": float(res_d.slope),
        "slope_free_se": float(res_d.stderr),
        "intercept_free": float(res_d.intercept),
        "r2_free": float(res_d.rvalue**2),
        "slope_origin": s0,
        "dilatancy_dphi_dgamma": float(1.0 / s0),
        "points": [{"phi": x["phi"], "gamma_j": x["gamma_j"], "rev_rmsd": x.get("rev_rmsd", None)} for x in rows],
    }

def fit_sj_symmetrized(path_pos, path_neg, phi0, phi_min=0.0, phi_max=1.0):
    if not (os.path.exists(path_pos) and os.path.exists(path_neg)):
        return None
    rp = {round(x["phi"], 6): abs(x["gamma_j"]) for x in load_csv(path_pos) if x["jammed"] == 1 and x["gamma_j"] != 0.0 and phi_min - 1e-9 <= x["phi"] <= phi_max + 1e-9}
    rn = {round(x["phi"], 6): abs(x["gamma_j"]) for x in load_csv(path_neg) if x["jammed"] == 1 and x["gamma_j"] != 0.0 and phi_min - 1e-9 <= x["phi"] <= phi_max + 1e-9}
    phis = sorted(set(rp) & set(rn))
    if len(phis) < 2:
        return None
    ph = np.array(phis)
    gp = np.array([rp[p] for p in phis])
    gn = np.array([rn[p] for p in phis])
    gm = 0.5 * (gp + gn)
    asym = np.abs(gp - gn) / gm
    res = linregress(ph, gm)
    pred = res.intercept + res.slope * ph
    rmse = float(np.sqrt(np.mean((gm - pred) ** 2)))
    dp = phi0 - ph
    s0 = float(np.sum(dp * gm) / np.sum(dp * dp))
    return {
        "n_pts": len(phis),
        "phi_range": [float(ph.min()), float(ph.max())],
        "intercept_phi": float(res.intercept),
        "slope_dgamma_dphi": float(res.slope),
        "dilatancy_free": float(-1.0 / res.slope),
        "dilatancy_origin": float(1.0 / s0),
        "phi0_lin": float(-res.intercept / res.slope),
        "r2": float(res.rvalue**2),
        "rmse": rmse,
        "mean_rel_asym": float(np.mean(asym)),
        "max_rel_asym": float(np.max(asym)),
        "signed_mean_diff_pos_minus_neg": float(np.mean(gp - gn)),
    }

def main():
    out = {}

    if os.path.exists("fcc_benchmark.json"):
        out["fcc_and_crystal_benchmarks"] = json.load(open("fcc_benchmark.json"))

    # Compression rate & N-scaling runs
    algo_runs = {}
    for key, fn in [
        ("n500_r1e5_a5", "tls5_n500_r1e5.csv"),
        ("n500_r2e6_a5_p35", "tls5_n500_r2e6.csv"),
        ("n500_r2e6_a5_p45_s302", "tls5_n500_r2e6_s302.csv"),
        ("n500_r2e6_a5_p45_s303", "tls5_n500_r2e6_s303.csv"),
        ("n500_r4e7_a5_p45", "tls5_n500_slow.csv"),
        ("n250_r2e6_a5_p45", "tls5_n250_r2e6_s251.csv"),
        ("n1000_r2e6_a5_p45", "tls5_n1000_r2e6_s501.csv"),
        ("n1000_r5e7_a5_p45", "tls5_n1000_slow.csv"),
        ("n2000_r2e6_a5_p45", "tls5_n2000_r2e6_s601.csv"),
        ("n2000_push_r5e7", "tls5_n2000_push.csv"),
        ("n4000_r5e6_r1e5", "tls5_n4000_r5e6_s701.csv"),
    ]:
        r = last_phi_cdr(fn)
        if r:
            algo_runs[key] = r
    out["compression_runs"] = algo_runs

    n500_vals = [algo_runs[k]["phi"] for k in ("n500_r2e6_a5_p35", "n500_r2e6_a5_p45_s302", "n500_r2e6_a5_p45_s303") if k in algo_runs]
    if n500_vals:
        out["n500_r2e6_stats"] = {
            "n": len(n500_vals),
            "vals": n500_vals,
            "mean": float(np.mean(n500_vals)),
            "sd": float(np.std(n500_vals, ddof=1)) if len(n500_vals) > 1 else 0.0,
            "se": float(np.std(n500_vals, ddof=1) / math.sqrt(len(n500_vals))) if len(n500_vals) > 1 else 0.0,
        }

    if os.path.exists("jline_n1000.csv"):
        out["jline_n1000"] = load_csv("jline_n1000.csv")

    if os.path.exists("dgamma_conv.csv"):
        drows = load_csv("dgamma_conv.csv")
        by_phi = {}
        for r in drows:
            k = f"{r['phi']:.3f}"
            by_phi.setdefault(k, []).append(r)
        conv_summary = {}
        for k, grp in by_phi.items():
            gs = [x["gamma_j"] for x in grp]
            conv_summary[k] = {
                "rows": grp,
                "gamma_min": float(min(gs)),
                "gamma_max": float(max(gs)),
                "rel_spread": float((max(gs) - min(gs)) / np.mean(gs)),
            }
        out["dgamma_convergence"] = conv_summary

    if os.path.exists("dgamma_conv_n1000.csv"):
        drows1k = load_csv("dgamma_conv_n1000.csv")
        gs1k = [x["gamma_j"] for x in drows1k]
        out["dgamma_convergence_n1000"] = {
            "0.700": {
                "rows": drows1k,
                "gamma_min": float(min(gs1k)),
                "gamma_max": float(max(gs1k)),
                "rel_spread": float((max(gs1k) - min(gs1k)) / np.mean(gs1k)),
            }
        }

    # All certificates (isotropic + sheared)
    certs = {}
    for name in [
        "cert_n250_iso", "cert_n500_iso", "cert_n500_iso_s2", "cert_n500_iso_s3",
        "cert_n1000_iso", "cert_n2000_iso",
        "cert_n500_sj700", "cert_n500_sj685", "cert_n1000_sj700", "cert_n2000_sj700",
    ]:
        fn = f"certs/{name}.json"
        if not os.path.exists(fn):
            continue
        d = json.load(open(fn))
        c_entry = {
            "N": d["N"], "L": d["L"], "gamma": d["gamma"], "phi": d["phi"],
            "min_gap": d["min_gap"], "overlap_free": d["overlap_free"],
            "P_D": d["P_D"],
            "contact_plateau": d["contact_plateau"],
            "lp_self_stress": d.get("lp_self_stress"),
            "order": d.get("order_and_fractionation"),
            "moduli_scaling": {},
        }
        ms = d.get("moduli_scaling", {})
        for k, v in ms.items():
            c_entry["moduli_scaling"][k] = {mk: mv for mk, mv in v.items() if mk != "eig_low"}
        pts = sorted([(float(k), v["G"], v["B"], v["Z_nr"], v["f_ratt"]) for k, v in ms.items() if v.get("G", 0) > 0 and v.get("n_neg_nonrot", 1) == 0])
        if len(pts) >= 2:
            lg_dp = np.log([x[0] for x in pts])
            lg_G = np.log([x[1] for x in pts])
            res = linregress(lg_dp, lg_G)
            c_entry["G_dphi_exponent"] = float(res.slope)
        certs[name] = c_entry
    out["certificates"] = certs

    # Physical ARC phi_J^0 values for the six isotropic parents
    arc_phi0 = {
        "N250": 0.70813721,
        "N500": 0.71066846,
        "N500_s2": 0.70951001,
        "N500_s3": 0.70673340,
        "N1000": 0.71074756,
        "N2000": 0.71084424,
    }
    out["parent_arc_phi_J0"] = arc_phi0

    # SJ fits across all sizes, seeds, and +/- gamma directions
    sj = {}
    sj["n250_pos"] = fit_sj_slope("sj_n250_slow.csv", arc_phi0["N250"])
    sj["n250_neg"] = fit_sj_slope("sj_n250_neg.csv", arc_phi0["N250"])
    sj["n250_sym"] = fit_sj_symmetrized("sj_n250_slow.csv", "sj_n250_neg.csv", arc_phi0["N250"])

    sj["n500_slow_pos"] = fit_sj_slope("sj_n500_slow.csv", arc_phi0["N500"])
    sj["n500_slow_neg"] = fit_sj_slope("sj_n500_neg.csv", arc_phi0["N500"])
    sj["n500_slow_sym"] = fit_sj_symmetrized("sj_n500_slow.csv", "sj_n500_neg.csv", arc_phi0["N500"])
    sj["n500_slow_sym_675_705"] = fit_sj_symmetrized("sj_n500_slow.csv", "sj_n500_neg.csv", arc_phi0["N500"], phi_min=0.675, phi_max=0.705)

    sj["n500_s2_pos"] = fit_sj_slope("sj_n500_s2_pos.csv", arc_phi0["N500_s2"])
    sj["n500_s2_neg"] = fit_sj_slope("sj_n500_s2_neg.csv", arc_phi0["N500_s2"])
    sj["n500_s2_sym"] = fit_sj_symmetrized("sj_n500_s2_pos.csv", "sj_n500_s2_neg.csv", arc_phi0["N500_s2"])

    sj["n500_s3_pos"] = fit_sj_slope("sj_n500_s3_pos.csv", arc_phi0["N500_s3"])
    sj["n500_s3_neg"] = fit_sj_slope("sj_n500_s3_neg.csv", arc_phi0["N500_s3"])
    sj["n500_s3_sym"] = fit_sj_symmetrized("sj_n500_s3_pos.csv", "sj_n500_s3_neg.csv", arc_phi0["N500_s3"])

    sj["n1000_slow_pos"] = fit_sj_slope("sj_n1000_slow.csv", arc_phi0["N1000"])
    sj["n1000_slow_neg"] = fit_sj_slope("sj_n1000_neg.csv", arc_phi0["N1000"])
    sj["n1000_slow_sym"] = fit_sj_symmetrized("sj_n1000_slow.csv", "sj_n1000_neg.csv", arc_phi0["N1000"])

    sj["n2000_slow_pos"] = fit_sj_slope("sj_n2000_slow.csv", arc_phi0["N2000"])
    sj["n2000_slow_neg"] = fit_sj_slope("sj_n2000_neg.csv", arc_phi0["N2000"])
    sj["n2000_slow_sym"] = fit_sj_symmetrized("sj_n2000_slow.csv", "sj_n2000_neg.csv", arc_phi0["N2000"])

    # Common high-density window [0.685, 0.710] symmetrized collapse across N=500, 1000, 2000
    sj["n500_sym_w685"] = fit_sj_symmetrized("sj_n500_slow.csv", "sj_n500_neg.csv", arc_phi0["N500"], phi_min=0.685)
    sj["n1000_sym_w685"] = fit_sj_symmetrized("sj_n1000_slow.csv", "sj_n1000_neg.csv", arc_phi0["N1000"], phi_min=0.685)
    sj["n2000_sym_w685"] = fit_sj_symmetrized("sj_n2000_slow.csv", "sj_n2000_neg.csv", arc_phi0["N2000"], phi_min=0.685)

    # 3-seed N=500 ensemble statistics on common grid [0.675, 0.705] (and [0.685, 0.705])
    seed_keys = ["n500_slow_sym_675_705", "n500_s2_sym", "n500_s3_sym"]
    if all(sj.get(k) is not None for k in seed_keys):
        dils = [sj[k]["dilatancy_free"] for k in seed_keys]
        asyms = [sj[k]["mean_rel_asym"] for k in seed_keys]
        out["n500_sj_3seed_ensemble_675_705"] = {
            "seeds": ["cert_n500_iso", "cert_n500_iso_s2", "cert_n500_iso_s3"],
            "dilatancy_vals": dils,
            "dilatancy_mean": float(np.mean(dils)),
            "dilatancy_sd": float(np.std(dils, ddof=1)),
            "dilatancy_se": float(np.std(dils, ddof=1) / math.sqrt(len(dils))),
            "mean_rel_asym_vals": asyms,
            "mean_rel_asym_avg": float(np.mean(asyms)),
        }
    w685_705 = [
        fit_sj_symmetrized("sj_n500_slow.csv", "sj_n500_neg.csv", arc_phi0["N500"], phi_min=0.685, phi_max=0.705),
        fit_sj_symmetrized("sj_n500_s2_pos.csv", "sj_n500_s2_neg.csv", arc_phi0["N500_s2"], phi_min=0.685, phi_max=0.705),
        fit_sj_symmetrized("sj_n500_s3_pos.csv", "sj_n500_s3_neg.csv", arc_phi0["N500_s3"], phi_min=0.685, phi_max=0.705),
    ]
    if all(x is not None for x in w685_705):
        dils2 = [x["dilatancy_free"] for x in w685_705]
        out["n500_sj_3seed_ensemble_685_705"] = {
            "seeds": ["cert_n500_iso", "cert_n500_iso_s2", "cert_n500_iso_s3"],
            "dilatancy_vals": dils2,
            "dilatancy_mean": float(np.mean(dils2)),
            "dilatancy_sd": float(np.std(dils2, ddof=1)),
            "dilatancy_se": float(np.std(dils2, ddof=1) / math.sqrt(len(dils2))),
        }

    sj["n500_eq643"] = fit_sj_slope("sj_n500_eq643.csv", 0.686934)
    out["sj_boundaries"] = {k: v for k, v in sj.items() if v is not None}

    with open("summary.json", "w") as f:
        json.dump(out, f, indent=2)
    print("Wrote summary.json")

if __name__ == "__main__":
    main()
