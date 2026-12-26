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
    dphi = np.array([phi0 - x["phi"] for x in rows])
    gam = np.array([abs(x["gamma_j"]) for x in rows])
    res = linregress(dphi, gam)
    # Also forced through origin: s = sum(dphi*gam) / sum(dphi^2)
    s0 = float(np.sum(dphi * gam) / np.sum(dphi * dphi))
    return {
        "n_pts": len(rows),
        "phi_range": [float(min(x["phi"] for x in rows)), float(max(x["phi"] for x in rows))],
        "gamma_range": [float(gam.min()), float(gam.max())],
        "slope_free": float(res.slope),
        "slope_free_se": float(res.stderr),
        "intercept_free": float(res.intercept),
        "r2_free": float(res.rvalue**2),
        "slope_origin": s0,
        "dilatancy_dphi_dgamma": float(1.0 / s0),
        "points": [{"phi": x["phi"], "gamma_j": x["gamma_j"], "rev_rmsd": x.get("rev_rmsd", None)} for x in rows],
    }

def main():
    out = {}

    if os.path.exists("fcc_benchmark.json"):
        out["fcc_and_crystal_benchmarks"] = json.load(open("fcc_benchmark.json"))

    # Algorithm shootout & rate scaling (N=500)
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

    # N=500 mean +/- SE across 3 seeds at rate=2e-6
    n500_vals = [algo_runs[k]["phi"] for k in ("n500_r2e6_a5_p35", "n500_r2e6_a5_p45_s302", "n500_r2e6_a5_p45_s303") if k in algo_runs]
    if n500_vals:
        out["n500_r2e6_stats"] = {
            "n": len(n500_vals),
            "vals": n500_vals,
            "mean": float(np.mean(n500_vals)),
            "sd": float(np.std(n500_vals, ddof=1)) if len(n500_vals) > 1 else 0.0,
            "se": float(np.std(n500_vals, ddof=1) / math.sqrt(len(n500_vals))) if len(n500_vals) > 1 else 0.0,
        }

    # Physical state-following J-line
    if os.path.exists("jline_n1000.csv"):
        out["jline_n1000"] = load_csv("jline_n1000.csv")

    # Certificates compact summary
    certs = {}
    for name in ["cert_n500_iso", "cert_n1000_iso", "cert_n2000_iso", "cert_n4000_iso", "cert_n500_sj700"]:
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
        # Shear modulus scaling exponent if >= 2 dphis
        pts = sorted([(float(k), v["G"], v["B"], v["Z_nr"], v["f_ratt"]) for k, v in ms.items() if v.get("G", 0) > 0])
        if len(pts) >= 2:
            lg_dp = np.log([x[0] for x in pts])
            lg_G = np.log([x[1] for x in pts])
            res = linregress(lg_dp, lg_G)
            c_entry["G_dphi_exponent"] = float(res.slope)
        certs[name] = c_entry
    out["certificates"] = certs

    # SJ fits
    sj = {}
    if "cert_n500_iso" in certs:
        sj["n500_slow_pos"] = fit_sj_slope("sj_n500_slow.csv", certs["cert_n500_iso"]["phi"])
        sj["n500_slow_neg"] = fit_sj_slope("sj_n500_neg.csv", certs["cert_n500_iso"]["phi"])
    if "cert_n1000_iso" in certs:
        sj["n1000_slow_pos"] = fit_sj_slope("sj_n1000_slow.csv", certs["cert_n1000_iso"]["phi"])
    if os.path.exists("sj_n500_eq643.csv"):
        # Reference phi_J0 from jline or max phi
        sj["n500_eq643"] = fit_sj_slope("sj_n500_eq643.csv", 0.690)
    out["sj_boundaries"] = sj

    with open("summary.json", "w") as f:
        json.dump(out, f, indent=2)
    print("Wrote summary.json")

if __name__ == "__main__":
    main()
