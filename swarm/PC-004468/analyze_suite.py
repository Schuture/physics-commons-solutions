#!/usr/bin/env python3
"""Parse PC-004468 suite and production outputs into clean summary & convergence tables."""
import os
import sys
import json
import numpy as np


def parse_header(path):
    with open(path) as f:
        line = f.readline().strip().lstrip("# ")
    kv = {}
    for tok in line.split():
        if "=" in tok:
            k, v = tok.split("=", 1)
            try:
                kv[k] = float(v)
            except ValueError:
                kv[k] = v
    return kv


def row_at(data, t_target):
    i = int(np.argmin(np.abs(data[:, 0] - t_target)))
    return data[i]


def summarize_run(prefix):
    p1 = f"{prefix}_1t.dat"
    if not os.path.exists(p1):
        return None
    h = parse_header(p1)
    d = np.loadtxt(p1)
    return h, d


def main():
    base = sys.argv[1] if len(sys.argv) > 1 else ".tmp/PC-004468"
    suite = os.path.join(base, "suite")
    out_json = {}

    print("=== S1. Naive vs CM at T=10 (dt=0.2) ===")
    s1 = []
    for name in [
        "naive_p1_h16", "naive_p1_h30", "naive_p1_h50", "cm_p1_t10",
        "naive_p3_h16", "naive_p3_h30", "naive_p3_h50", "cm_p3_t10",
    ]:
        res = summarize_run(os.path.join(suite, name))
        if not res:
            continue
        h, d = res
        r = d[-1]
        rec = dict(name=name, phi_RLG=h["phi_RLG"], e10=float(r[1]), p10=float(r[2]),
                   c10=float(r[3]), DrR10=float(r[5]), r_chi=h["r_chi"], r_MC=h["r_MC"],
                   R0=float(r[10]), chi0=float(r[11]), elapsed=h["elapsed"])
        s1.append(rec)
        print(f"  {name:14s}: e(10)={r[1]:.5e} p(10)={r[2]:.5e} c(10)={r[3]:.5f} DrR(10)={r[5]:.4f} "
              f"rc={h['r_chi']:.2e} R0={r[10]:.5f} chi0={r[11]:+.2e} ({h['elapsed']:.2f}s)")
    out_json["S1_naive_vs_cm"] = s1

    print("\n=== S2. Uniform dt convergence at T=20 (dt=0.4, 0.2, 0.1, 0.05) ===")
    s2 = []
    for tag in ["p1", "p3"]:
        for dt in ["0.4", "0.2", "0.1", "0.05"]:
            res = summarize_run(os.path.join(suite, f"dt_{tag}_{dt}"))
            if not res:
                continue
            h, d = res
            r = d[-1]
            rec = dict(tag=tag, dt=float(dt), N=int(h["N"]), e20=float(r[1]), p20=float(r[2]),
                       c20=float(r[3]), DrR20=float(r[5]), R_min=h["R_min"], r_chi=h["r_chi"],
                       r_MC=h["r_MC"], max_hf=h["max_hf_err"], elapsed=h["elapsed"])
            s2.append(rec)
            print(f"  {tag} dt={dt:4s} (N={int(h['N']):3d}): e={r[1]:.5e} p={r[2]:.5e} c={r[3]:.5f} DrR={r[5]:.4f} "
                  f"Rmin={h['R_min']:.4f} rc={h['r_chi']:.2e} ({h['elapsed']:.1f}s)")
    out_json["S2_dt_uniform_t20"] = s2

    print("\n=== S3. Ablations at phi_RLG=3.0, T=50 (dt0=0.1, dt_max=0.5, nmc=16384) ===")
    s3 = []
    abl_list = [
        ("ref_corr_eigh_b10", os.path.join(base, "v2_p6_fa1")),
        ("ref_fa0", os.path.join(base, "v2_p6_fa0")),
        ("ref_blk00", os.path.join(base, "cv_p6_16k_row")),
        ("ref_chicv0", os.path.join(base, "chk_p6_t50_16k")),
        ("abl_pchol", os.path.join(suite, "abl_pchol")),
        ("abl_ctol6", os.path.join(suite, "abl_ctol6")),
        ("abl_ctol9", os.path.join(suite, "abl_ctol9")),
        ("abl_ctol14", os.path.join(suite, "abl_ctol14")),
        ("abl_blk05", os.path.join(suite, "abl_blk05")),
        ("abl_blk20", os.path.join(suite, "abl_blk20")),
        ("abl_upad1", os.path.join(suite, "abl_upad1")),
    ]
    for label, pref in abl_list:
        res = summarize_run(pref)
        if not res:
            continue
        h, d = res
        r = d[-1]
        rec = dict(label=label, e50=float(r[1]), p50=float(r[2]), c50=float(r[3]), DrR50=float(r[5]),
                   rank=int(h["rank"]), ess=h["min_ess"], r_chi=h["r_chi"], r_MC=h["r_MC"],
                   R_min=h["R_min"], G_min=h["G_min"], elapsed=h["elapsed"])
        s3.append(rec)
        print(f"  {label:20s}: e={r[1]:.5e} p={r[2]:.5e} c={r[3]:.5f} DrR={r[5]:.4f} "
              f"rk={int(h['rank']):3d} ess={h['min_ess']:.3f} rc={h['r_chi']:.2e} ({h['elapsed']:.1f}s)")
    out_json["S3_ablations_p3_t50"] = s3

    print("\n=== S4a. nmc convergence at phi_RLG=3.0, T=50 ===")
    s4_nmc = []
    for nmc in [2048, 4096, 8192, 16384, 32768]:
        res = summarize_run(os.path.join(suite, f"nmc_p3_{nmc}"))
        if not res:
            continue
        h, d = res
        r = d[-1]
        rec = dict(nmc=nmc, e50=float(r[1]), p50=float(r[2]), c50=float(r[3]), DrR50=float(r[5]),
                   r_chi=h["r_chi"], r_MC=h["r_MC"], corr_min_ev=h["corr_min_ev"], elapsed=h["elapsed"])
        s4_nmc.append(rec)
        print(f"  nmc={nmc:5d}: e={r[1]:.5e} p={r[2]:.5e} c={r[3]:.5f} DrR={r[5]:.4f} "
              f"rc={h['r_chi']:.2e} rM={h['r_MC']:.2e} min_ev={h['corr_min_ev']:+.2e} ({h['elapsed']:.1f}s)")
    out_json["S4_nmc_p3_t50"] = s4_nmc

    print("\n=== S4b. 4-seed independent MC error bars ===")
    s4_seed = {}
    for tag in ["p1", "p3"]:
        vals = []
        for sd in [42, 99, 137, 271]:
            res = summarize_run(os.path.join(suite, f"seed_{tag}_t50_{sd}"))
            if not res:
                continue
            h, d = res
            r = d[-1]
            vals.append([float(r[1]), float(r[2]), float(r[3]), float(r[5])])
            print(f"  {tag} T=50 seed={sd:3d}: e={r[1]:.5e} p={r[2]:.5e} c={r[3]:.5f} DrR={r[5]:.4f} rc={h['r_chi']:.2e}")
        if vals:
            arr = np.array(vals)
            mean = np.mean(arr, axis=0)
            se = np.std(arr, axis=0, ddof=1) / np.sqrt(len(arr))
            print(f"  => {tag} T=50 MEAN+-SE (n={len(arr)}): e={mean[0]:.5e}+-{se[0]:.2e}, "
                  f"p={mean[1]:.5e}+-{se[1]:.2e}, c={mean[2]:.5f}+-{se[2]:.5f}, DrR={mean[3]:.4f}+-{se[3]:.4f}")
            s4_seed[f"{tag}_t50"] = dict(n=len(arr), mean=mean.tolist(), se=se.tolist(), raw=vals)
    # Also p3 T=200 two seeds
    vals200 = []
    for sd, pref in [(42, os.path.join(base, "prod_p3_t200")), (99, os.path.join(suite, "seed_p3_t200_99"))]:
        res = summarize_run(pref)
        if res:
            h, d = res
            r = d[-1]
            vals200.append([float(r[1]), float(r[2]), float(r[3]), float(r[5])])
            print(f"  p3 T=200 seed={sd:3d}: e={r[1]:.5e} p={r[2]:.5e} c={r[3]:.5f} DrR={r[5]:.4f} rc={h['r_chi']:.2e}")
    if len(vals200) == 2:
        arr = np.array(vals200)
        mean = np.mean(arr, axis=0); se = np.std(arr, axis=0, ddof=1) / np.sqrt(2)
        print(f"  => p3 T=200 MEAN+-SE (n=2): e={mean[0]:.5e}+-{se[0]:.2e}, p={mean[1]:.5e}+-{se[1]:.2e}, "
              f"c={mean[2]:.5f}+-{se[2]:.5f}, DrR={mean[3]:.4f}+-{se[3]:.4f}")
        s4_seed["p3_t200"] = dict(n=2, mean=mean.tolist(), se=se.tolist(), raw=vals200)
    out_json["S4_seeds"] = s4_seed

    print("\n=== S5. dt_max convergence at T=50 (phi_RLG=5.0) and T=100 (phi_RLG=1.0, 3.0) ===")
    s5 = []
    for label, pref in [
        ("p5_t50_dt05", os.path.join(base, "p50_t50")),
        ("p5_t50_dt025", os.path.join(suite, "dt_p5_t50_025")),
        ("p3_t100_dt10", os.path.join(suite, "dt_p3_t100_100")),
        ("p3_t100_dt05", os.path.join(base, "prod_p3_t100")),
        ("p3_t100_dt025", os.path.join(suite, "dt_p3_t100_025")),
        ("p1_t100_dt05", os.path.join(base, "prod_p1_t100")),
        ("p1_t100_dt025", os.path.join(suite, "dt_p1_t100_025")),
    ]:
        res = summarize_run(pref)
        if not res:
            continue
        h, d = res
        r = d[-1]
        rec = dict(label=label, N=int(h["N"]), tmax=h["tmax"], e=float(r[1]), p=float(r[2]),
                   c=float(r[3]), DrR=float(r[5]), R_min=h["R_min"], r_chi=h["r_chi"], elapsed=h["elapsed"])
        s5.append(rec)
        print(f"  {label:16s} (N={int(h['N']):3d}): e={r[1]:.5e} p={r[2]:.5e} c={r[3]:.5f} DrR={r[5]:.4f} "
              f"Rmin={h['R_min']:.4f} rc={h['r_chi']:.2e}")
    out_json["S5_dt_max_long"] = s5

    print("\n=== S6. Long-time production scan across jamming (RLG units) ===")
    s6 = []
    for label, pref in [
        ("phi1.0_T100", os.path.join(base, "prod_p1_t100")),
        ("phi2.0_T200", os.path.join(base, "prod_p2_t200")),
        ("phi2.5_T200", os.path.join(base, "p25_t200")),
        ("phi3.0_T200", os.path.join(base, "prod_p3_t200")),
        ("phi3.0_T350", os.path.join(base, "prod_p3_t350")),
        ("phi4.0_T200", os.path.join(base, "p40_t200")),
        ("phi5.0_T100", os.path.join(base, "p50_t100")),
    ]:
        res = summarize_run(pref)
        if not res:
            continue
        h, d = res
        t, e, p, c, DrR, kap, MCd, d2C = d[:,0], d[:,1], d[:,2], d[:,3], d[:,5], d[:,6], d[:,7], d[:,9]
        pts = {}
        for tt in [1, 5, 10, 20, 50, 100, 200, 350]:
            if tt <= t[-1] + 0.1:
                rr = row_at(d, tt)
                pts[str(tt)] = dict(t=float(rr[0]), e=float(rr[1]), p=float(rr[2]), c=float(rr[3]), DrR=float(rr[5]))
        # Energy balance [0.5, 5], [5, 20], [20, 50], [50, 100]
        eb = {}
        for a, b in [(0.5, 5), (5, 20), (20, 50), (50, 100)]:
            if b <= t[-1]:
                m = (t >= a) & (t <= b) & np.isfinite(d2C)
                if np.sum(m) >= 3:
                    de = e[m][0] - e[m][-1]; id2c = np.trapezoid(d2C[m], t[m])
                    eb[f"{a}-{b}"] = float(de / id2c) if id2c > 0 else None
        raw_cond = h.get("raw_max", 0) / max(h.get("raw_min", 1e-300), 1e-300)
        rec = dict(label=label, phi_RLG=h["phi_RLG"], tmax=h["tmax"], N=int(h["N"]), nmc=int(h["nmc"]),
                   r_chi=h["r_chi"], r_MC=h["r_MC"], R_min=h["R_min"], G_min=h["G_min"],
                   min_ess=h["min_ess"], max_hf_err=h["max_hf_err"], top_frac=h["top_frac"],
                   raw_min=h.get("raw_min"), raw_max=h.get("raw_max"), raw_cond=raw_cond,
                   corr_min_ev=h["corr_min_ev"], corr_max_ev=h["corr_max_ev"],
                   max_MC_minus_2e=float(np.max(np.abs(MCd - 2*e))),
                   max_kap_minus_cmp=float(np.max(np.abs(kap - (c - p)))),
                   max_chi0=float(np.max(np.abs(d[:, 11]))),
                   elapsed=h["elapsed"], points=pts, eb_ratio=eb)
        s6.append(rec)
        print(f"  {label:12s}: e(T)={e[-1]:.4e} p(T)={p[-1]:.4e} c(T)={c[-1]:.4f} DrR(T)={DrR[-1]:.4f} "
              f"raw_cond={raw_cond:.2e} top={h['top_frac']:.3f} |MC-2e|={rec['max_MC_minus_2e']:.1e} "
              f"|chi0|={rec['max_chi0']:.1e} Rmin={h['R_min']:.3e} ess={h['min_ess']:.3f} eb={eb}")
    out_json["S6_production"] = s6

    out_path = os.path.join(base, "suite_summary.json")
    with open(out_path, "w") as f:
        json.dump(out_json, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
