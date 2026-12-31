#!/usr/bin/env python3
"""Run the complete zero-bulk-fit EPM suite, baselines, ablations, error separation, and convergence tables."""
import argparse
import json
import math
import os
import re
import subprocess
import sys
import numpy as np
from scipy.stats import spearmanr

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)
from analyze import average_curves, compare_curves, curve_metrics, load_curve, load_sites, load_seq, summarize_probe


def run_epm(epm_bin, sites, seq, out_curve, out_drops="", oracle_seq=None, mode="scalar",
            kernel="eshelby", esh_disc="fd", init="map", drop="cond", drop_src="core",
            renewal="seq_mem", renew_type="total", no_ratchet=1, modulus="hom", M=0, gmax=0.35,
            dg=0.0005, nreal=10, seed=1, eps_scale=1.0):
    cmd = [
        epm_bin,
        "--sites", ",".join(sites),
        "--seq", ",".join(seq),
        "--mode", mode,
        "--kernel", kernel,
        "--esh_disc", esh_disc,
        "--init", init,
        "--drop", drop,
        "--drop_src", drop_src,
        "--renewal", renewal,
        "--renew_type", renew_type,
        "--no_ratchet", str(no_ratchet),
        "--modulus", modulus,
        "--gmax", str(gmax),
        "--dg", str(dg),
        "--nreal", str(nreal),
        "--seed", str(seed),
        "--eps_scale", str(eps_scale),
        "--out", out_curve,
    ]
    if M > 0:
        cmd += ["--M", str(M)]
    if out_drops:
        cmd += ["--drops", out_drops]
    if oracle_seq:
        cmd += ["--oracle_seq", ",".join(oracle_seq)]
    res = subprocess.run(cmd, stderr=subprocess.PIPE, stdout=subprocess.PIPE, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"epm failed: {' '.join(cmd)}\n{res.stderr}")
    return out_curve


def drop_stats(paths, min_drop=1e-4):
    if isinstance(paths, str):
        paths = [paths]
    rows = []
    for path in paths:
        if not os.path.exists(path):
            continue
        with open(path) as f:
            for line in f:
                if line.startswith("#") or not line.strip():
                    continue
                vals = [float(x) for x in line.split()]
                if vals[1] >= min_drop:
                    rows.append(vals[1])
    if not rows:
        return {"n": 0, "mean": 0.0, "std": 0.0, "max": 0.0}
    a = np.array(rows)
    return {"n": int(len(a)), "mean": float(a.mean()), "std": float(a.std()), "max": float(a.max())}


def analyze_kernel(path, dg_step=0.0005):
    if not os.path.exists(path):
        return None
    h = open(path).readline()
    kv = {m.group(1): float(m.group(2)) for m in re.finditer(r"(\w+)=([^\s]+)", h)}
    d = np.loadtxt(path)
    M = int(kv["M"]); L = kv["L"]; G0 = kv["G0"]; K0 = kv["K0"]
    ds_atom = d[:, 2].reshape(M, M) - G0 * dg_step
    ds1_atom = d[:, 3].reshape(M, M)
    m1_bulk = -L * L * float(ds1_atom.mean()) / (2.0 * G0)
    m2_bulk = -L * L * float(ds_atom.mean()) / (2.0 * G0)
    ia = np.unravel_index(np.argmin(ds_atom), (M, M))
    k = np.fft.fftfreq(M) * M
    mu_star = G0 * K0 / (G0 + K0)
    Ac = (L / M) ** 2
    res = {
        "gamma": kv["gam"], "G0": G0, "K0": K0, "L": L, "M": M,
        "dsig_bulk": kv["dsig_bulk"], "m1_bulk": m1_bulk, "m2_bulk": m2_bulk,
        "m_abs_bulk": float(math.hypot(m1_bulk, m2_bulk)),
        "angle_phi_deg": float(math.degrees(math.atan2(m2_bulk, m1_bulk))),
        "m_fm_same_site": kv["m_fm"],
        "atom_core_min": float(ds_atom[ia]),
        "core_3x3_sum": float(np.sum(np.roll(np.roll(ds_atom, -ia[0] + 1, 0), -ia[1] + 1, 1)[:3, :3])),
    }
    for disc in ["fd", "cont"]:
        if disc == "fd":
            kx, ky = np.meshgrid(np.sin(np.pi * k / M), np.sin(np.pi * k / M))
        else:
            kx, ky = np.meshgrid(k, k)
        k2 = kx ** 2 + ky ** 2; k2[0, 0] = 1.0
        n1, n2 = (kx ** 2 - ky ** 2) / k2, 2.0 * kx * ky / k2
        g12, g22 = n1 * n2, n2 * n2
        g12[0, 0] = 0.0; g22[0, 0] = 0.0
        e1 = np.zeros((M, M)); e2 = np.zeros((M, M))
        e1[ia] = m1_bulk / Ac; e2[ia] = m2_bulk / Ac
        f1, f2 = np.fft.fft2(e1), np.fft.fft2(e2)
        o2 = -2.0 * mu_star * (g12 * f1 + g22 * f2); o2[0, 0] = -2.0 * G0 * f2[0, 0]
        ds_e = np.fft.ifft2(o2).real
        mask = np.ones((M, M), dtype=bool); mask[ia] = False
        res[f"corr_all_{disc}"] = float(np.corrcoef(ds_atom.ravel(), ds_e.ravel())[0, 1])
        res[f"corr_ff_{disc}"] = float(np.corrcoef(ds_atom[mask], ds_e[mask])[0, 1])
        res[f"esh_core_{disc}"] = float(ds_e[ia])
        r2 = (np.minimum(np.arange(M), M - np.arange(M))[:, None] ** 2
              + np.minimum(np.arange(M), M - np.arange(M))[None, :] ** 2)
        r2 = np.roll(np.roll(r2, ia[0], 0), ia[1], 1)
        ker = np.exp(-r2 / (2.0 * 0.7 ** 2)); ker /= ker.sum()
        f1s, f2s = np.fft.fft2(m1_bulk / Ac * ker), np.fft.fft2(m2_bulk / Ac * ker)
        o2s = -2.0 * mu_star * (g12 * f1s + g22 * f2s); o2s[0, 0] = -2.0 * G0 * f2s[0, 0]
        ds_es = np.fft.ifft2(o2s).real
        res[f"corr_spread_{disc}"] = float(np.corrcoef(ds_atom.ravel(), ds_es.ravel())[0, 1])
        res[f"esh_spread_core_{disc}"] = float(ds_es[ia])
    return res


def safe_exists(paths):
    return all(os.path.exists(p) and os.path.getsize(p) > 200 for p in paths)


def compute_corr_block(rows):
    out = {}
    g0_arr = np.array([r["G0"] for r in rows], dtype=float)
    for k in ["G_eff", "s_peak", "s_ss", "overshoot"]:
        xr = np.array([r["ref"][k] for r in rows], dtype=float)
        yp = np.array([r["pred"][k] for r in rows], dtype=float)
        rp = float(np.corrcoef(xr, yp)[0, 1]) if len(xr) >= 2 else float("nan")
        rs = float(spearmanr(xr, yp).statistic) if len(xr) >= 2 else float("nan")
        rp_g0 = float(np.corrcoef(xr, g0_arr)[0, 1]) if len(xr) >= 2 else float("nan")
        rs_g0 = float(spearmanr(xr, g0_arr).statistic) if len(xr) >= 2 else float("nan")
        out[k] = {
            "n": int(len(xr)),
            "epm_pearson": rp,
            "epm_spearman": rs,
            "G0_baseline_pearson": rp_g0,
            "G0_baseline_spearman": rs_g0,
        }
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw-dir", default=os.path.join(SCRIPT_DIR, "data", "raw"),
                    help="Directory containing sim_glass outputs (configs, AQS, probes, kernels)")
    ap.add_argument("--out-dir", default=os.path.join(SCRIPT_DIR, "data"),
                    help="Directory for summary.json and summary CSVs")
    ap.add_argument("--tmp-dir", default=os.environ.get("TMPDIR", os.path.join(SCRIPT_DIR, ".tmp")),
                    help="Scratch directory for intermediate EPM .dat outputs")
    ap.add_argument("--epm-bin", default="",
                    help="Path to compiled epm binary (default: <tmp-dir>/epm)")
    args = ap.parse_args()

    RAW = args.raw_dir
    OUT = args.out_dir
    TMP = args.tmp_dir
    EPM = args.epm_bin if args.epm_bin else os.path.join(TMP, "epm")
    os.makedirs(OUT, exist_ok=True)
    os.makedirs(TMP, exist_ok=True)

    summary = {
        "kernels": {}, "probes": {}, "ensemble": {}, "oracle_coverage": {},
        "ablations": {}, "w_conv": {}, "L_conv": {}, "matrix_cmp": {},
        "matrix_separation": {}, "per_sample": {}, "dg_check": {}, "diagnostic_eps_scale": {},
    }

    # 1. Atomistic kernels
    for ktag, kf in [("poly_012", "kern_poly_012.dat"), ("poly_0065", "kern_poly_0065.dat"), ("blj_037", "kern_blj_037.dat")]:
        ak = analyze_kernel(os.path.join(RAW, kf))
        if ak:
            summary["kernels"][ktag] = ak
            print(f"[KERNEL] {ktag}: m2={ak['m2_bulk']:.3f} |m|={ak['m_abs_bulk']:.3f} phi={ak['angle_phi_deg']:.1f}deg corr_fd={ak['corr_all_fd']:.3f} corr_spread_fd={ak['corr_spread_fd']:.3f} atom_core={ak['atom_core_min']:.4f} esh_core={ak['esh_core_fd']:.4f} core3x3={ak['core_3x3_sum']:.4f}")

    # 2. Ensemble (2D-POLY M=4 w=10 R_in=5.6419 & 2D-BLJ M=4 w=9.90 R_in=5.586)
    print("\n=== ENSEMBLE ZERO-FIT: 2D-POLY (M=4, w=10, R_in=5.6419) & 2D-BLJ (M=4, w=9.90, R_in=5.586) ===")
    ps_rows = []
    configs = [
        ("poly_025", [f"{RAW}/aqs_poly_025_s{s}.dat" for s in [1,2,3]],
         [f"{RAW}/pr_poly_025_s{s}_fm564_s.dat" for s in [1,2,3]],
         [f"{RAW}/pr_poly_025_s{s}_fm564_q.dat" for s in [1,2,3]],
         [f"{RAW}/or_poly_025_s{s}_fm564_q.dat" for s in [1,2,3]],
         [f"{RAW}/dr_poly_025_s{s}.dat" for s in [1,2,3]], 0.35, 0.20, 0.0005),
        ("poly_012", [f"{RAW}/aqs_poly_012_s{s}.dat" for s in [1,2,3]],
         [f"{RAW}/pr_poly_012_s{s}_fm564_s.dat" for s in [1,2,3]],
         [f"{RAW}/pr_poly_012_s{s}_fm564_q.dat" for s in [1,2,3]],
         [f"{RAW}/or_poly_012_s{s}_fm564_q.dat" for s in [1,2,3]],
         [f"{RAW}/dr_poly_012_s{s}.dat" for s in [1,2,3]], 0.35, 0.20, 0.0005),
        ("poly_0065", [f"{RAW}/aqs_poly_0065_s{s}.dat" for s in [1,2,3]],
         [f"{RAW}/pr_poly_0065_s{s}_fm564_s.dat" for s in [1,2,3]],
         [f"{RAW}/pr_poly_0065_s{s}_fm564_q.dat" for s in [1,2,3]],
         [f"{RAW}/or_poly_0065_s{s}_fm564_q.dat" for s in [1,2,3]],
         [f"{RAW}/dr_poly_0065_s{s}.dat" for s in [1,2,3]], 0.35, 0.20, 0.0005),
        ("blj_070", [f"{RAW}/aqs_blj_070_s1.dat"],
         [f"{RAW}/pr_blj_070_s1_fm559_s.dat"],
         [f"{RAW}/pr_blj_070_s1_fm559_q.dat"],
         [f"{RAW}/or_blj_070_s1_fm559_q.dat"],
         [f"{RAW}/dr_blj_070_s1.dat"], 0.35, 0.20, 0.0005),
        ("blj_037", [f"{RAW}/aqs_blj_037_s1.dat", f"{RAW}/aqs_blj_037_s2.dat"],
         [f"{RAW}/pr_blj_037_s1_fm559_s.dat", f"{RAW}/pr_blj_037_s2_fm559_s.dat"],
         [f"{RAW}/pr_blj_037_s1_fm559_q.dat", f"{RAW}/pr_blj_037_s2_fm559_q.dat"],
         [f"{RAW}/or_blj_037_s1_fm559_q.dat", f"{RAW}/or_blj_037_s2_fm559_q.dat"],
         [f"{RAW}/dr_blj_037_s1.dat", f"{RAW}/dr_blj_037_s2.dat"], 0.35, 0.20, 0.0005),
    ]

    for tag, aqs_p, sites_p, seq_p, or_p, dr_p, gmax, gss, dg in configs:
        avail_a = [p for p in aqs_p if os.path.exists(p) and os.path.getsize(p) > 200]
        avail_s = [p for p in sites_p if os.path.exists(p) and os.path.getsize(p) > 200]
        avail_q = [p for p in seq_p if os.path.exists(p) and os.path.getsize(p) > 200]
        avail_o = [p for p in or_p if os.path.exists(p) and os.path.getsize(p) > 200]
        if not avail_a or not avail_s or not avail_q:
            continue
        g_r, s_r, sem_r, _ = average_curves(avail_a)
        pr = summarize_probe(avail_s, avail_q)
        # Also record mean U_IS/N from AQS files (gamma=0 row, col 3)
        u_is_vals = [float(load_curve(p)[1][0, 3]) for p in avail_a]
        fmax_vals = [float(np.max(load_curve(p)[1][:, 6])) for p in avail_a]
        pr["U_IS_per_N_mean"] = float(np.mean(u_is_vals))
        pr["aqs_max_fmax"] = float(np.max(fmax_vals))
        summary["probes"][tag] = pr
        if avail_o:
            osq = np.vstack([load_seq(p) for p in avail_o])
            osq1 = osq[osq[:, 2].astype(int) == 1]
            pr["n_oracle_samples"] = len(avail_o)
            pr["oracle_files"] = [os.path.basename(p) for p in avail_o]
            pr["oracle_tauc_mean"] = float(osq1[:, 5].mean()) if len(osq1) else None
            pr["oracle_dt_mean"] = float(osq1[:, 6].mean()) if len(osq1) else None
            pr["oracle_m2_mean"] = float(osq1[:, 10].mean()) if len(osq1) else None
        else:
            pr["n_oracle_samples"] = 0
            pr["oracle_files"] = []
        mu_star = pr["G0"] * pr["K0"] / (pr["G0"] + pr["K0"])
        ep_mean = pr["by_n"].get(1, {}).get("m2_mean", 0.0) / (pr["w"] ** 2)
        pr["dimless_s_n1"] = float(pr["x_proj_std"] / max(1e-9, 2.0 * mu_star * 0.6366 * ep_mean))

        row = {
            "aqs_metrics": curve_metrics(g_r, s_r, gss),
            "models": {},
            "n_samples": len(avail_a),
            "n_oracle_samples": len(avail_o),
            "oracle_files": [os.path.basename(p) for p in avail_o],
        }
        np.savetxt(os.path.join(OUT, f"aqs_{tag}_mean.csv"), np.column_stack([g_r, s_r, sem_r]),
                   delimiter=",", header="gamma,sigma_xy,sem", comments="")

        variants = [
            ("scalar_seq_mem", dict(mode="scalar", renewal="seq_mem", no_ratchet=1)),
            ("scalar_seq_mem_ratchet", dict(mode="scalar", renewal="seq_mem", no_ratchet=0)),
            ("scalar_markov", dict(mode="scalar", renewal="markov", no_ratchet=1)),
            ("scalar_seq_stat", dict(mode="scalar", renewal="seq_stat", no_ratchet=1)),
            ("scalar_fixed_init", dict(mode="scalar", renewal="fixed_init", no_ratchet=1)),
            ("tensor_seq_mem", dict(mode="tensor", renewal="seq_mem", no_ratchet=1)),
            ("scalar_mf", dict(mode="scalar", kernel="meanfield", renewal="seq_mem", no_ratchet=1)),
        ]
        if avail_o:
            variants.append(("scalar_bulk_oracle", dict(mode="scalar", renewal="bulk_oracle", no_ratchet=1, oracle_seq=avail_o)))
            variants.append(("tensor_bulk_oracle", dict(mode="tensor", renewal="bulk_oracle", no_ratchet=1, oracle_seq=avail_o)))
        for vname, kw in variants:
            outc = os.path.join(TMP, f"epm_ens_{tag}_{vname}.dat")
            outd = os.path.join(TMP, f"dr_ens_{tag}_{vname}.dat")
            run_epm(EPM, avail_s, avail_q, outc, outd, gmax=gmax, dg=dg, nreal=30, seed=101, **kw)
            _, ep = load_curve(outc)
            cmp = compare_curves(g_r, s_r, ep[:, 0], ep[:, 1], gss)
            cmp["drops_epm"] = drop_stats(outd)
            cmp["drops_aqs"] = drop_stats(dr_p)
            row["models"][vname] = cmp
            if vname in ("scalar_seq_mem", "tensor_seq_mem", "scalar_bulk_oracle"):
                np.savetxt(os.path.join(OUT, f"epm_{tag}_{vname}.csv"), ep, delimiter=",",
                           header="gamma,sigma_xy,LOC,G,mean_tau_c", comments="")
        summary["ensemble"][tag] = row
        m = row["aqs_metrics"]
        print(f"\n[{tag}] n={len(avail_a)} n_oracle={len(avail_o)} AQS: G={m['G_eff']:.3f} spk={m['s_peak']:.3f}@{m['g_peak']:.3f} sss={m['s_ss']:.3f} os={m['overshoot']:.3f} | probe: G0={pr['G0']:.3f} x1={pr['x_proj_mean']:.3f} mu_loc={pr['mu_loc_mean']:.2f} r_mem={pr.get('corr_tauc_mem',0):.3f} oracle_tc={pr.get('oracle_tauc_mean')}")
        for vname, c in row["models"].items():
            print(f"  {vname:22s}: nrmse={c['nrmse_ss']:.3f} relG={c['rel_G']:+.3f} spk={c['pred']['s_peak']:.3f}({c['rel_s_peak']:+.2f}) gpk={c['pred']['g_peak']:.3f} sss={c['pred']['s_ss']:.3f}({c['rel_s_ss']:+.2f}) os={c['pred']['overshoot']:.3f}")

        # Per-sample zero-fit predictions + whole-box input G0 baseline + matched per-sample oracle
        or_map = {os.path.basename(p).replace("or_", "pr_"): p for p in avail_o}
        for sa, ss, sq in zip(avail_a, avail_s, avail_q):
            _, a1 = load_curve(sa)
            mr = curve_metrics(a1[:, 0], a1[:, 1], gss)
            shdr, _ = load_sites(ss)
            g0_s = float(shdr.get("G0", 0.0))
            k0_s = float(shdr.get("K0", 0.0))
            oc = os.path.join(TMP, f"epm_ps_{os.path.basename(ss)}.dat")
            run_epm(EPM, [ss], [sq], oc, mode="scalar", renewal="seq_mem", init="map", gmax=gmax, dg=dg, nreal=10, seed=7)
            _, p1 = load_curve(oc)
            mp = curve_metrics(p1[:, 0], p1[:, 1], gss)
            cmp_ps = compare_curves(a1[:, 0], a1[:, 1], p1[:, 0], p1[:, 1], gss)
            or_match = or_map.get(os.path.basename(sq))
            or_ps_nrmse = None
            if or_match and os.path.exists(or_match):
                oc_or = os.path.join(TMP, f"epm_ps_or_{os.path.basename(ss)}.dat")
                run_epm(EPM, [ss], [sq], oc_or, oracle_seq=[or_match], mode="scalar", renewal="bulk_oracle", no_ratchet=1, init="map", gmax=gmax, dg=dg, nreal=10, seed=7)
                _, po1 = load_curve(oc_or)
                or_ps_nrmse = float(compare_curves(a1[:, 0], a1[:, 1], po1[:, 0], po1[:, 1], gss)["nrmse_ss"])
            ps_rows.append({
                "tag": tag,
                "potential": "poly" if tag.startswith("poly") else "blj",
                "aqs_file": os.path.basename(sa),
                "sites_file": os.path.basename(ss),
                "G0": g0_s,
                "K0": k0_s,
                "ref": mr,
                "pred": mp,
                "nrmse_ss": float(cmp_ps["nrmse_ss"]),
                "oracle_nrmse_ss": or_ps_nrmse,
            })

    # Record explicit N=1600 oracle coverage counts
    by_grp = {}
    tot_s = 0
    tot_o = 0
    grp_with_o = 0
    for tag, row in summary["ensemble"].items():
        ns = row["n_samples"]
        no = row["n_oracle_samples"]
        tot_s += ns
        tot_o += no
        if no > 0:
            grp_with_o += 1
        by_grp[tag] = {
            "n_samples": ns,
            "n_oracle_samples": no,
            "oracle_files": row["oracle_files"],
            "seq_mem_nrmse": row["models"]["scalar_seq_mem"]["nrmse_ss"],
            "oracle_nrmse": row["models"]["scalar_bulk_oracle"]["nrmse_ss"] if "scalar_bulk_oracle" in row["models"] else None,
        }
    ps_with_or = [r for r in ps_rows if r.get("oracle_nrmse_ss") is not None]
    ps_or_wins = sum(1 for r in ps_with_or if r["nrmse_ss"] < r["oracle_nrmse_ss"])
    summary["oracle_coverage"] = {
        "N1600_total_samples": tot_s,
        "N1600_oracle_samples": tot_o,
        "N1600_total_groups": len(summary["ensemble"]),
        "N1600_groups_with_oracle": grp_with_o,
        "per_sample_oracle_compared": len(ps_with_or),
        "per_sample_seq_mem_beats_oracle": ps_or_wins,
        "by_group": by_grp,
    }
    print(f"\n=== ORACLE COVERAGE (N=1600): {tot_o}/{tot_s} samples across {grp_with_o}/{len(summary['ensemble'])} groups; per-sample wins {ps_or_wins}/{len(ps_with_or)} ===")

    # Cross-sample, within-potential, and G0-only baseline correlations
    if len(ps_rows) >= 4:
        poly_rows = [r for r in ps_rows if r["potential"] == "poly"]
        blj_rows = [r for r in ps_rows if r["potential"] == "blj"]
        max_geff_diff = float(max(abs(r["pred"]["G_eff"] - r["G0"]) for r in ps_rows))
        summary["per_sample"] = {
            "max_abs_diff_pred_Geff_vs_G0": max_geff_diff,
            "correlations_all": compute_corr_block(ps_rows),
            "correlations_poly": compute_corr_block(poly_rows) if len(poly_rows) >= 3 else {},
            "correlations_blj": compute_corr_block(blj_rows) if len(blj_rows) >= 3 else {},
            "rows": ps_rows,
        }
        print(f"\n=== PER-SAMPLE CORRELATIONS vs G0-ONLY BASELINE (max|pred_G_eff - G0| = {max_geff_diff:.3e}) ===")
        for label, blk in [
            (f"ALL (n={len(ps_rows)})", summary["per_sample"]["correlations_all"]),
            (f"2D-POLY (n={len(poly_rows)})", summary["per_sample"]["correlations_poly"]),
            (f"2D-BLJ (n={len(blj_rows)})", summary["per_sample"]["correlations_blj"]),
        ]:
            print(f"  [{label}]")
            for k, v in blk.items():
                print(f"    {k:10s}: EPM r={v['epm_pearson']:+.3f} (rho={v['epm_spearman']:+.3f}) | G0-only r={v['G0_baseline_pearson']:+.3f} (rho={v['G0_baseline_spearman']:+.3f})")

    # 3. Full Ablation Matrix
    print("\n=== FULL ABLATION MATRIX (poly_0065 ultrastable brittle, n=3) ===")
    for tag in ["poly_0065", "poly_012", "blj_037"]:
        if tag not in summary["ensemble"]:
            continue
        if tag.startswith("poly"):
            avail_a = [f"{RAW}/aqs_{tag}_s{s}.dat" for s in [1,2,3]]
            avail_s = [f"{RAW}/pr_{tag}_s{s}_fm564_s.dat" for s in [1,2,3]]
            avail_q = [f"{RAW}/pr_{tag}_s{s}_fm564_q.dat" for s in [1,2,3]]
            avail_o = [f"{RAW}/or_{tag}_s{s}_fm564_q.dat" for s in [1,2,3]]
            gmax, gss = 0.35, 0.20
        else:
            avail_a = [f"{RAW}/aqs_blj_037_s{s}.dat" for s in [1,2] if safe_exists([f"{RAW}/aqs_blj_037_s{s}.dat"])]
            avail_s = [f"{RAW}/pr_blj_037_s{s}_fm559_s.dat" for s in [1,2] if safe_exists([f"{RAW}/pr_blj_037_s{s}_fm559_s.dat"])]
            avail_q = [f"{RAW}/pr_blj_037_s{s}_fm559_q.dat" for s in [1,2] if safe_exists([f"{RAW}/pr_blj_037_s{s}_fm559_q.dat"])]
            avail_o = [f"{RAW}/or_blj_037_s{s}_fm559_q.dat" for s in [1,2] if safe_exists([f"{RAW}/or_blj_037_s{s}_fm559_q.dat"])]
            gmax, gss = 0.35, 0.20
        g_r, s_r, _, _ = average_curves(avail_a)
        abl_specs = [
            ("baseline_seq_mem_nr", dict(mode="scalar", kernel="eshelby", esh_disc="fd", init="map", drop="cond", renewal="seq_mem", renew_type="total", no_ratchet=1, modulus="hom")),
            ("with_ratchet", dict(mode="scalar", kernel="eshelby", esh_disc="fd", init="map", drop="cond", renewal="seq_mem", renew_type="total", no_ratchet=0, modulus="hom")),
            ("esh_cont", dict(mode="scalar", kernel="eshelby", esh_disc="cont", init="map", drop="cond", renewal="seq_mem", renew_type="total", no_ratchet=1, modulus="hom")),
            ("kernel_meanfield", dict(mode="scalar", kernel="meanfield", init="map", drop="cond", renewal="seq_mem", renew_type="total", no_ratchet=1, modulus="hom")),
            ("renewal_markov", dict(mode="scalar", kernel="eshelby", init="map", drop="cond", renewal="markov", renew_type="total", no_ratchet=1, modulus="hom")),
            ("renewal_seq_stat", dict(mode="scalar", kernel="eshelby", init="map", drop="cond", renewal="seq_stat", renew_type="total", no_ratchet=1, modulus="hom")),
            ("renewal_fixed_init", dict(mode="scalar", kernel="eshelby", init="map", drop="cond", renewal="fixed_init", renew_type="total", no_ratchet=1, modulus="hom")),
            ("renewal_none", dict(mode="scalar", kernel="eshelby", init="map", drop="cond", renewal="none", renew_type="total", no_ratchet=1, modulus="hom")),
            ("renew_residual", dict(mode="scalar", kernel="eshelby", init="map", drop="cond", renewal="seq_mem", renew_type="residual", no_ratchet=1, modulus="hom")),
            ("drop_indep", dict(mode="scalar", kernel="eshelby", init="map", drop="indep", renewal="seq_mem", renew_type="total", no_ratchet=1, modulus="hom")),
            ("drop_const", dict(mode="scalar", kernel="eshelby", init="map", drop="const", renewal="seq_mem", renew_type="total", no_ratchet=1, modulus="hom")),
            ("init_shuffled", dict(mode="scalar", kernel="eshelby", init="shuffled", drop="cond", renewal="seq_mem", renew_type="total", no_ratchet=1, modulus="hom")),
            ("modulus_het", dict(mode="scalar", kernel="eshelby", init="map", drop="cond", renewal="seq_mem", renew_type="total", no_ratchet=1, modulus="het")),
            ("modulus_evolving", dict(mode="scalar", kernel="eshelby", init="map", drop="cond", renewal="seq_mem", renew_type="total", no_ratchet=1, modulus="evolving")),
            ("mode_tensor", dict(mode="tensor", kernel="eshelby", init="map", drop="cond", renewal="seq_mem", renew_type="total", no_ratchet=1, modulus="hom")),
        ]
        if avail_o:
            abl_specs.append(("oracle_bulk_ss", dict(mode="scalar", kernel="eshelby", init="map", drop="cond", renewal="bulk_oracle", oracle_seq=avail_o, renew_type="total", no_ratchet=1, modulus="hom")))
        res_t = {}
        for aname, kw in abl_specs:
            oc = os.path.join(TMP, f"epm_abl_{tag}_{aname}.dat")
            run_epm(EPM, avail_s, avail_q, oc, gmax=gmax, dg=0.0005, nreal=30, seed=101, **kw)
            _, ep = load_curve(oc)
            c = compare_curves(g_r, s_r, ep[:, 0], ep[:, 1], gss)
            res_t[aname] = c
            if tag == "poly_0065":
                print(f"  {aname:24s}: nrmse={c['nrmse_ss']:.3f} relG={c['rel_G']:+.3f} spk={c['pred']['s_peak']:.3f}({c['rel_s_peak']:+.2f}) gpk={c['pred']['g_peak']:.3f} sss={c['pred']['s_ss']:.3f}({c['rel_s_ss']:+.2f}) os={c['pred']['overshoot']:.3f}")
        summary["ablations"][tag] = res_t

    # 4. Coarse-graining block size w convergence (L=40: M=8 w=5, M=4 w=10, M=2 w=20)
    print("\n=== w-CONVERGENCE (exact non-overlapping A_p = A_c = w^2) ===")
    w_specs = [
        ("poly_025", 8, 5.0, f"{RAW}/pr_poly_025_s1_fm282_s.dat", f"{RAW}/pr_poly_025_s1_fm282_q.dat", f"{RAW}/aqs_poly_025_s1.dat"),
        ("poly_025", 4, 10.0, f"{RAW}/pr_poly_025_s1_fm564_s.dat", f"{RAW}/pr_poly_025_s1_fm564_q.dat", f"{RAW}/aqs_poly_025_s1.dat"),
        ("poly_025", 2, 20.0, f"{RAW}/pr_poly_025_s1_fm1128_s.dat", f"{RAW}/pr_poly_025_s1_fm1128_q.dat", f"{RAW}/aqs_poly_025_s1.dat"),
        ("poly_012", 8, 5.0, f"{RAW}/pr_poly_012_s1_fm282_s.dat", f"{RAW}/pr_poly_012_s1_fm282_q.dat", f"{RAW}/aqs_poly_012_s1.dat"),
        ("poly_012", 4, 10.0, f"{RAW}/pr_poly_012_s1_fm564_s.dat", f"{RAW}/pr_poly_012_s1_fm564_q.dat", f"{RAW}/aqs_poly_012_s1.dat"),
        ("poly_012", 2, 20.0, f"{RAW}/pr_poly_012_s1_fm1128_s.dat", f"{RAW}/pr_poly_012_s1_fm1128_q.dat", f"{RAW}/aqs_poly_012_s1.dat"),
        ("poly_0065", 8, 5.0, f"{RAW}/pr_poly_0065_s1_fm282_s.dat", f"{RAW}/pr_poly_0065_s1_fm282_q.dat", f"{RAW}/aqs_poly_0065_s1.dat"),
        ("poly_0065", 4, 10.0, f"{RAW}/pr_poly_0065_s1_fm564_s.dat", f"{RAW}/pr_poly_0065_s1_fm564_q.dat", f"{RAW}/aqs_poly_0065_s1.dat"),
        ("poly_0065", 2, 20.0, f"{RAW}/pr_poly_0065_s1_fm1128_s.dat", f"{RAW}/pr_poly_0065_s1_fm1128_q.dat", f"{RAW}/aqs_poly_0065_s1.dat"),
        ("blj_070", 8, 4.95, f"{RAW}/pr_blj_070_s1_fm279_s.dat", f"{RAW}/pr_blj_070_s1_fm279_q.dat", f"{RAW}/aqs_blj_070_s1.dat"),
        ("blj_070", 4, 9.90, f"{RAW}/pr_blj_070_s1_fm559_s.dat", f"{RAW}/pr_blj_070_s1_fm559_q.dat", f"{RAW}/aqs_blj_070_s1.dat"),
        ("blj_070", 2, 19.80, f"{RAW}/pr_blj_070_s1_fm1117_s.dat", f"{RAW}/pr_blj_070_s1_fm1117_q.dat", f"{RAW}/aqs_blj_070_s1.dat"),
        ("blj_037", 8, 4.95, f"{RAW}/pr_blj_037_s1_fm279_s.dat", f"{RAW}/pr_blj_037_s1_fm279_q.dat", f"{RAW}/aqs_blj_037_s1.dat"),
        ("blj_037", 4, 9.90, f"{RAW}/pr_blj_037_s1_fm559_s.dat", f"{RAW}/pr_blj_037_s1_fm559_q.dat", f"{RAW}/aqs_blj_037_s1.dat"),
        ("blj_037", 2, 19.80, f"{RAW}/pr_blj_037_s1_fm1117_s.dat", f"{RAW}/pr_blj_037_s1_fm1117_q.dat", f"{RAW}/aqs_blj_037_s1.dat"),
    ]
    for tag, M, w, sf, qf, af in w_specs:
        if not safe_exists([sf, qf, af]):
            continue
        pr = summarize_probe([sf], [qf])
        _, a = load_curve(af)
        oc = os.path.join(TMP, f"epm_w_{tag}_M{M}.dat")
        run_epm(EPM, [sf], [qf], oc, mode="scalar", renewal="seq_mem", gmax=0.35, dg=0.0005, nreal=20, seed=11)
        _, p = load_curve(oc)
        c = compare_curves(a[:, 0], a[:, 1], p[:, 0], p[:, 1], 0.20)
        summary["w_conv"][f"{tag}_M{M}"] = {
            "M": M, "w": w, "R_in": pr["R_in"], "mu_loc": pr["mu_loc_mean"], "G0": pr["G0"],
            "x_proj": pr["x_proj_mean"], "m2_n1": pr["by_n"].get(1, {}).get("m2_mean", 0.0),
            "tc_n5": pr["by_n"].get(5, {}).get("tau_c_mean", 0.0), "cmp": c,
        }
        print(f"  {tag:10s} M={M} w={w:5.2f} R={pr['R_in']:5.2f}: mu_loc/G0={pr['mu_loc_mean']/pr['G0']:.2f} x1={pr['x_proj_mean']:.3f} m2_1={pr['by_n'].get(1,{}).get('m2_mean',0):.3f} | nrmse={c['nrmse_ss']:.3f} spk={c['pred']['s_peak']:.3f}({c['rel_s_peak']:+.2f}) sss={c['pred']['s_ss']:.3f}({c['rel_s_ss']:+.2f})")

    # 5. System-size L convergence (EPM pooled M=4,8,16,32 and optional atomistic L=60 M=6)
    print("\n=== L-CONVERGENCE (fixed w=10.0: EPM M=4,8,16,32 & atomistic L=60 if present) ===")
    for tp in ["012", "0065"]:
        a60 = f"{RAW}/aqs_poly3600_{tp}_s1.dat"
        s60 = f"{RAW}/pr_poly3600_{tp}_s1_fm564_s.dat"
        q60 = f"{RAW}/pr_poly3600_{tp}_s1_fm564_q.dat"
        o60 = f"{RAW}/or_poly3600_{tp}_s1_fm564_q.dat"
        if safe_exists([a60, s60, q60]):
            _, ar = load_curve(a60)
            pr60 = summarize_probe([s60], [q60])
            if os.path.exists(o60):
                osq = load_seq(o60); osq1 = osq[osq[:, 2].astype(int) == 1]
                pr60["oracle_tauc_mean"] = float(osq1[:, 5].mean()) if len(osq1) else None
            for M_e in [6, 12, 24]:
                oc = os.path.join(TMP, f"epm_L60_{tp}_M{M_e}.dat")
                init_m = "map" if M_e == 6 else "pool"
                run_epm(EPM, [s60], [q60], oc, mode="scalar", init=init_m, renewal="seq_mem", M=M_e, gmax=0.30, dg=0.0005, nreal=(20 if M_e <= 12 else 5), seed=19)
                _, ep = load_curve(oc)
                c = compare_curves(ar[:, 0], ar[:, 1], ep[:, 0], ep[:, 1], 0.20)
                summary["L_conv"][f"poly_{tp}_L60_M{M_e}"] = {
                    "L": 60, "M": M_e, "w": 10.0, "init": init_m,
                    "probe_mu_loc": pr60["mu_loc_mean"], "probe_x1": pr60["x_proj_mean"],
                    "oracle_tc": pr60.get("oracle_tauc_mean"), "cmp": c,
                }
                if M_e == 6 and os.path.exists(o60):
                    oc_o60 = os.path.join(TMP, f"epm_L60_{tp}_M6_oracle.dat")
                    run_epm(EPM, [s60], [q60], oc_o60, oracle_seq=[o60], mode="scalar", init="map", renewal="bulk_oracle", no_ratchet=1, M=6, gmax=0.30, dg=0.0005, nreal=20, seed=19)
                    _, epo = load_curve(oc_o60)
                    summary["L_conv"][f"poly_{tp}_L60_M6"]["oracle_cmp"] = compare_curves(ar[:, 0], ar[:, 1], epo[:, 0], epo[:, 1], 0.20)
                print(f"  poly_{tp} L=60 M={M_e:2d} ({init_m}): nrmse={c['nrmse_ss']:.3f} spk={c['pred']['s_peak']:.3f}({c['rel_s_peak']:+.2f}) sss={c['pred']['s_ss']:.3f}({c['rel_s_ss']:+.2f}) (AQS60 spk={c['ref']['s_peak']:.3f} sss={c['ref']['s_ss']:.3f})")
        ps_list = [f"{RAW}/pr_poly_{tp}_s{s}_fm564_s.dat" for s in [1,2,3]]
        pq_list = [f"{RAW}/pr_poly_{tp}_s{s}_fm564_q.dat" for s in [1,2,3]]
        if safe_exists(ps_list + pq_list):
            for M_e in [4, 8, 16, 32]:
                oc = os.path.join(TMP, f"epm_Lpool_{tp}_M{M_e}.dat")
                run_epm(EPM, ps_list, pq_list, oc, mode="scalar", init="pool", renewal="seq_mem", M=M_e, gmax=0.35, dg=0.0005, nreal=(20 if M_e <= 16 else 4), seed=23)
                _, ep = load_curve(oc)
                cm = curve_metrics(ep[:, 0], ep[:, 1], 0.20)
                summary["L_conv"][f"epm_pool_{tp}_M{M_e}"] = {"L": 10 * M_e, "M": M_e, "metrics": cm}
                print(f"  epm_pool_{tp} M={M_e:2d} (L={10*M_e:3d}): spk={cm['s_peak']:.3f}@{cm['g_peak']:.3f} sss={cm['s_ss']:.3f} os={cm['overshoot']:.3f}")

    # 6. Matrix constraints comparison & explicit separation of boundary vs drop rule
    print("\n=== MATRIX CONSTRAINTS COMPARISON (FM vs SM[k=0.10*G0] vs TM[h=0.01*G0]: core vs all) ===")
    for base_tag, mtag, af, sf, qf in [
        ("poly_025_s1", "fm_564", f"{RAW}/aqs_poly_025_s1.dat", f"{RAW}/pr_poly_025_s1_fm564_s.dat", f"{RAW}/pr_poly_025_s1_fm564_q.dat"),
        ("poly_025_s1", "sm_01G", f"{RAW}/aqs_poly_025_s1.dat", f"{RAW}/pr_poly_025_s1_sm_s.dat", f"{RAW}/pr_poly_025_s1_sm_q.dat"),
        ("poly_025_s1", "tm_001G", f"{RAW}/aqs_poly_025_s1.dat", f"{RAW}/pr_poly_025_s1_tm_s.dat", f"{RAW}/pr_poly_025_s1_tm_q.dat"),
        ("poly_012_s1", "fm_564", f"{RAW}/aqs_poly_012_s1.dat", f"{RAW}/pr_poly_012_s1_fm564_s.dat", f"{RAW}/pr_poly_012_s1_fm564_q.dat"),
        ("poly_012_s1", "sm_01G", f"{RAW}/aqs_poly_012_s1.dat", f"{RAW}/pr_poly_012_s1_sm_s.dat", f"{RAW}/pr_poly_012_s1_sm_q.dat"),
        ("poly_012_s1", "tm_001G", f"{RAW}/aqs_poly_012_s1.dat", f"{RAW}/pr_poly_012_s1_tm_s.dat", f"{RAW}/pr_poly_012_s1_tm_q.dat"),
        ("poly_012_s1", "tm_004G", f"{RAW}/aqs_poly_012_s1.dat", f"{RAW}/pr_poly_012_s1_tm004_s.dat", f"{RAW}/pr_poly_012_s1_tm004_q.dat"),
        ("poly_0065_s1", "fm_564", f"{RAW}/aqs_poly_0065_s1.dat", f"{RAW}/pr_poly_0065_s1_fm564_s.dat", f"{RAW}/pr_poly_0065_s1_fm564_q.dat"),
        ("poly_0065_s1", "sm_01G", f"{RAW}/aqs_poly_0065_s1.dat", f"{RAW}/pr_poly_0065_s1_sm_s.dat", f"{RAW}/pr_poly_0065_s1_sm_q.dat"),
        ("poly_0065_s1", "tm_001G", f"{RAW}/aqs_poly_0065_s1.dat", f"{RAW}/pr_poly_0065_s1_tm_s.dat", f"{RAW}/pr_poly_0065_s1_tm_q.dat"),
        ("blj_070_s1", "fm_559", f"{RAW}/aqs_blj_070_s1.dat", f"{RAW}/pr_blj_070_s1_fm559_s.dat", f"{RAW}/pr_blj_070_s1_fm559_q.dat"),
        ("blj_037_s1", "fm_559", f"{RAW}/aqs_blj_037_s1.dat", f"{RAW}/pr_blj_037_s1_fm559_s.dat", f"{RAW}/pr_blj_037_s1_fm559_q.dat"),
    ]:
        if not safe_exists([af, sf, qf]):
            continue
        _, ar = load_curve(af)
        pr = summarize_probe([sf], [qf])
        entry = {"base": base_tag, "mat": mtag, "probe": pr, "epm": {}}
        for ds in (["core"] if mtag.startswith("fm") else ["core", "all"]):
            oc = os.path.join(TMP, f"epm_mat_{base_tag}_{mtag}_{ds}.dat")
            run_epm(EPM, [sf], [qf], oc, mode="scalar", drop_src=ds, renewal="seq_mem", no_ratchet=1, gmax=0.35, dg=0.0005, nreal=20, seed=31)
            _, ep = load_curve(oc)
            c = compare_curves(ar[:, 0], ar[:, 1], ep[:, 0], ep[:, 1], 0.20)
            entry["epm"][ds] = c
            if mtag in ("sm_01G", "tm_001G"):
                np.savetxt(os.path.join(OUT, f"epm_{base_tag}_{mtag}_{ds}.csv"), ep, delimiter=",",
                           header="gamma,sigma_xy,LOC,G,mean_tau_c", comments="")
            print(f"  {base_tag:12s} {mtag:8s} ds={ds:4s}: G0={pr['G0']:.3f} k={pr['k_soft']:.4f} h={pr['h_thaw']:.4f} mu={pr['mu_loc_mean']:5.2f} x1={pr['x_proj_mean']:.3f} r_in={pr['r_evt_frac_in']:.2f} | nrmse={c['nrmse_ss']:.3f} spk={c['pred']['s_peak']:.3f}({c['rel_s_peak']:+.3f}) gpk={c['pred']['g_peak']:.3f} sss={c['pred']['s_ss']:.3f}({c['rel_s_ss']:+.3f}) os={c['pred']['overshoot']:.3f}")
        summary["matrix_cmp"][f"{base_tag}_{mtag}"] = entry

    # Summarize error separation across the three 2D-POLY s1 samples
    poly_s1_tags = ["poly_025_s1", "poly_012_s1", "poly_0065_s1"]
    for label, mtag, ds in [
        ("fm_core", "fm_564", "core"),
        ("sm_01G_core", "sm_01G", "core"),
        ("sm_01G_all", "sm_01G", "all"),
        ("tm_001G_core", "tm_001G", "core"),
        ("tm_001G_all", "tm_001G", "all"),
    ]:
        keys = [f"{b}_{mtag}" for b in poly_s1_tags if f"{b}_{mtag}" in summary["matrix_cmp"] and ds in summary["matrix_cmp"][f"{b}_{mtag}"]["epm"]]
        if len(keys) == 3:
            pk_errs = [summary["matrix_cmp"][k]["epm"][ds]["rel_s_peak"] for k in keys]
            ss_errs = [summary["matrix_cmp"][k]["epm"][ds]["rel_s_ss"] for k in keys]
            nrmses = [summary["matrix_cmp"][k]["epm"][ds]["nrmse_ss"] for k in keys]
            summary["matrix_separation"][label] = {
                "samples": poly_s1_tags,
                "rel_s_peak_range": [float(min(pk_errs)), float(max(pk_errs))],
                "rel_s_ss_range": [float(min(ss_errs)), float(max(ss_errs))],
                "nrmse_range": [float(min(nrmses)), float(max(nrmses))],
                "rel_s_peak_by_sample": dict(zip(poly_s1_tags, pk_errs)),
                "rel_s_ss_by_sample": dict(zip(poly_s1_tags, ss_errs)),
                "nrmse_by_sample": dict(zip(poly_s1_tags, nrmses)),
            }

    # 7. dg check (aqs dg=0.0005 vs 0.001 on poly_0065_s1)
    if safe_exists([f"{RAW}/aqs_poly_0065_s1.dat", f"{RAW}/aqs_poly_0065_s1_dg001.dat"]):
        _, a5 = load_curve(f"{RAW}/aqs_poly_0065_s1.dat")
        _, a10 = load_curve(f"{RAW}/aqs_poly_0065_s1_dg001.dat")
        m_sub = a5[:, 0] <= 0.20 + 1e-12
        c = compare_curves(a5[m_sub, 0], a5[m_sub, 1], a10[:, 0], a10[:, 1], 0.15)
        summary["dg_check"] = c
        print(f"\n[dg check poly_0065_s1, 0.0005 vs 0.001 on g<=0.20]: nrmse={c['nrmse_ss']:.3f} rel_G={c['rel_G']:+.2e} rel_spk={c['rel_s_peak']:+.2e} d_gpk={c['d_g_peak']:+.4f} rel_sss={c['rel_s_ss']:+.4f}")

    # 8. Diagnostic scale-free check: FM sensitivity to uniform eps_scale (strictly DIAGNOSTIC!)
    print("\n=== DIAGNOSTIC: EPM sensitivity to uniform eps_scale (NOT zero-fit!) ===")
    diag_sc = {}
    for tag in ["poly_012", "poly_0065", "blj_037"]:
        if tag not in summary["ensemble"]:
            continue
        if tag.startswith("poly"):
            avail_a = [f"{RAW}/aqs_{tag}_s{s}.dat" for s in [1,2,3]]
            avail_s = [f"{RAW}/pr_{tag}_s{s}_fm564_s.dat" for s in [1,2,3]]
            avail_q = [f"{RAW}/pr_{tag}_s{s}_fm564_q.dat" for s in [1,2,3]]
            gmax, gss = 0.35, 0.20
        else:
            avail_a = [f"{RAW}/aqs_blj_037_s{s}.dat" for s in [1,2] if safe_exists([f"{RAW}/aqs_blj_037_s{s}.dat"])]
            avail_s = [f"{RAW}/pr_blj_037_s{s}_fm559_s.dat" for s in [1,2] if safe_exists([f"{RAW}/pr_blj_037_s{s}_fm559_s.dat"])]
            avail_q = [f"{RAW}/pr_blj_037_s{s}_fm559_q.dat" for s in [1,2] if safe_exists([f"{RAW}/pr_blj_037_s{s}_fm559_q.dat"])]
            gmax, gss = 0.35, 0.20
        g_r, s_r, _, _ = average_curves(avail_a)
        pr = summary["probes"][tag]
        ratio_mu = pr["mu_loc_mean"] / pr["G0"]
        diag_sc[tag] = {}
        for label, sc in [("zero_fit_1.0", 1.0), ("mu_loc_over_G0", ratio_mu), ("sc_2.0", 2.0), ("sc_3.0", 3.0)]:
            oc = os.path.join(TMP, f"epm_diag_{tag}_{label}.dat")
            run_epm(EPM, avail_s, avail_q, oc, mode="scalar", renewal="seq_mem", eps_scale=sc, gmax=gmax, dg=0.0005, nreal=20, seed=101)
            _, ep = load_curve(oc)
            c = compare_curves(g_r, s_r, ep[:, 0], ep[:, 1], gss)
            diag_sc[tag][label] = {"eps_scale": sc, "cmp": c}
            print(f"  {tag:10s} {label:16s} (sc={sc:.2f}): nrmse={c['nrmse_ss']:.3f} spk={c['pred']['s_peak']:.3f}({c['rel_s_peak']:+.2f}) gpk={c['pred']['g_peak']:.3f} sss={c['pred']['s_ss']:.3f}({c['rel_s_ss']:+.2f})")
    summary["diagnostic_eps_scale"] = diag_sc

    out_json = os.path.join(OUT, "summary.json")
    with open(out_json, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\nSaved {out_json}")


if __name__ == "__main__":
    main()
