#!/usr/bin/env python3
"""Reproduce raw-trajectory uncertainty and convergence diagnostics from replay/.

Computes directly from the ten raw PT JSONL files in replay/:
  1. Per-reference crossover fields e_m, finite-window overlap contrasts D_m,
     sample correlation corr(e_m, D_m), and per-reference split-half drift (h1 - h0).
  2. Joint covariance-aware two-radius rescaled estimates 2(<e_2 D_2> - <e_4 D_4>)
     and delta-method covariance SEs on 2(<e_2><D_2> - <e_4><D_4>).
  3. Leave-one-reference-out jackknife SEs for R_int, far-field contrast, and
     Ups_geom^D(4; R_int) combining cavity and bulk reference sets in quadrature.
"""

import argparse
import math
from pathlib import Path

import numpy as np

import analyze_rfot as ar

HERE = Path(__file__).resolve().parent


def solve_single(Q_by_rep, eps, beta_V, eps_grid):
    _, Q_all, log_denom, eps0 = ar.wham_mbar_free_energies(Q_by_rep, eps, beta_V)
    Qm, Qv, _ = ar.reweight_observables(Q_all, log_denom, beta_V, eps0, eps_grid)
    imax = int(np.argmax(Qv))
    es = float(eps_grid[imax])
    if 0 < imax < len(eps_grid) - 1:
        y0, y1, y2 = Qv[imax - 1], Qv[imax], Qv[imax + 1]
        denom = y0 - 2.0 * y1 + y2
        if abs(denom) > 1e-18:
            es = float(eps_grid[imax] + 0.5 * (y0 - y2) / denom * (eps_grid[1] - eps_grid[0]))
    return es, float(Qm[-1] - Qm[0])


def analyze_raw_pt(path):
    meta, rows = ar.load_jsonl(path)
    M = len(rows)
    beta_V = meta["V_eff"] / meta["T"]
    eps = np.asarray(meta["eps"], dtype=float)
    eps_grid = np.linspace(eps[0], eps[-1], 401)
    e_list, dq_list, prod_list, dh_list = [], [], [], []
    for r in rows:
        Q_full = [np.asarray(r["Q"][k], dtype=float) for k in range(len(eps))]
        Q_h0 = [q[: len(q) // 2] for q in Q_full]
        Q_h1 = [q[len(q) // 2 :] for q in Q_full]
        es, dq = solve_single(Q_full, eps, beta_V, eps_grid)
        e0, _ = solve_single(Q_h0, eps, beta_V, eps_grid)
        e1, _ = solve_single(Q_h1, eps, beta_V, eps_grid)
        e_list.append(es)
        dq_list.append(dq)
        prod_list.append(es * dq)
        dh_list.append(e1 - e0)
    e_arr = np.asarray(e_list)
    dq_arr = np.asarray(dq_list)
    pr_arr = np.asarray(prod_list)
    dh_arr = np.asarray(dh_list)
    cov = np.cov(e_arr, dq_arr, ddof=1)
    corr = cov[0, 1] / math.sqrt(cov[0, 0] * cov[1, 1]) if cov[0, 0] * cov[1, 1] > 0 else float("nan")
    me, mdq = float(e_arr.mean()), float(dq_arr.mean())
    var_prod = (mdq**2 * cov[0, 0] + me**2 * cov[1, 1] + 2.0 * me * mdq * cov[0, 1]) / M
    return dict(
        meta=meta,
        rows=rows,
        M=M,
        e_arr=e_arr,
        e_mean=me,
        e_se=float(e_arr.std(ddof=1) / math.sqrt(M)),
        dQ_mean=mdq,
        dQ_se=float(dq_arr.std(ddof=1) / math.sqrt(M)),
        corr=float(corr),
        mean_of_prods=float(pr_arr.mean()),
        mean_of_prods_se=float(pr_arr.std(ddof=1) / math.sqrt(M)),
        prod_of_means=me * mdq,
        prod_of_means_se_cov=math.sqrt(max(0.0, var_prod)),
        sh_mean=float(dh_arr.mean()),
        sh_se=float(dh_arr.std(ddof=1) / math.sqrt(M)),
    )


def pooled_dQ_asym(meta, rows):
    eps = np.asarray(meta["eps"], dtype=float)
    eps_grid = np.linspace(eps[0], eps[-1], 401)
    beta_V = meta["V_eff"] / meta["T"]
    Q_by_rep = [np.concatenate([r["Q"][k] for r in rows]) for k in range(len(eps))]
    _, Q_all, log_denom, eps0 = ar.wham_mbar_free_energies(Q_by_rep, eps, beta_V)
    Qm, _, _ = ar.reweight_observables(Q_all, log_denom, beta_V, eps0, eps_grid)
    return float(Qm[-1] - Qm[0])


def radial_stats(meta, rows):
    dr, nbin, R = meta["dr"], meta["nbin"], meta["R"]
    rc = (np.arange(nbin) + 0.5) * dr
    dq = (
        np.sum([r["q_mhi"] for r in rows], axis=0) / np.maximum(np.sum([r["c_mhi"] for r in rows], axis=0), 1.0)
        - np.sum([r["q_mlo"] for r in rows], axis=0) / np.maximum(np.sum([r["c_mlo"] for r in rows], axis=0), 1.0)
    )
    q_in = float(np.mean(dq[rc < 0.6 * R]))
    area = float(np.sum(np.maximum(dq, 0.0) / q_in * 2.0 * math.pi * rc * dr))
    far = float(np.mean(dq[(rc >= R + 2.5) & (rc <= R + 4.0)]))
    return math.sqrt(max(0.0, area / math.pi)), far


def jk_se(vals):
    arr = np.asarray(vals, dtype=float)
    n = len(arr)
    return math.sqrt((n - 1.0) / n * float(np.sum((arr - arr.mean()) ** 2)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", type=Path, default=HERE / "replay", help="directory of PT JSONL files")
    args = parser.parse_args()

    stats = {}
    print("Per-reference overlap-field covariance and split-half drift (h1 - h0)")
    for t in ("0.2", "0.115", "0.07"):
        for r in (2, 4):
            k = f"T{t}_R{r}"
            s = analyze_raw_pt(args.raw / f"cav_N576_{k}.jsonl")
            stats[k] = s
            print(
                f"  {k:9s}  e={s['e_mean']:.4f}+/-{s['e_se']:.4f}  D_m={s['dQ_mean']:.4f}+/-{s['dQ_se']:.4f}"
                f"  corr={s['corr']:+.2f}  <e*D>={s['mean_of_prods']:.4f}+/-{s['mean_of_prods_se']:.4f}"
                f"  sh={s['sh_mean']:+.4f}+/-{s['sh_se']:.4f}"
            )
    for t in ("0.2", "0.165", "0.115", "0.07"):
        s = analyze_raw_pt(args.raw / f"bulk_L8_T{t}.jsonl")
        stats[f"bulk_{t}"] = s
        print(
            f"  bulk_{t:5s}  e={s['e_mean']:.4f}+/-{s['e_se']:.4f}  D_m={s['dQ_mean']:.4f}+/-{s['dQ_se']:.4f}"
            f"  corr={s['corr']:+.2f}  sh={s['sh_mean']:+.4f}+/-{s['sh_se']:.4f}"
        )

    print("\nJoint covariance-aware two-radius rescaled estimates")
    for label, vkey, skey in (
        ("Per-ref 2(<e_2 D_2> - <e_4 D_4>)", "mean_of_prods", "mean_of_prods_se"),
        ("Delta-method 2(<e_2><D_2> - <e_4><D_4>)", "prod_of_means", "prod_of_means_se_cov"),
    ):
        by_t = {}
        print(f"  {label}:")
        for t in ("0.2", "0.115", "0.07"):
            s2, s4 = stats[f"T{t}_R2"], stats[f"T{t}_R4"]
            y = 2.0 * (s2[vkey] - s4[vkey])
            se = 2.0 * math.hypot(s2[skey], s4[skey])
            by_t[t] = (y, se)
            print(f"    T={float(t):.3f}: {y:+.4f} +/- {se:.4f}")
        diff = by_t["0.07"][0] - by_t["0.2"][0]
        dse = math.hypot(by_t["0.07"][1], by_t["0.2"][1])
        print(f"    0.070 minus 0.200: {diff:+.4f} +/- {dse:.4f}   one-SE [{diff - dse:+.4f}, {diff + dse:+.4f}]")

    print("\nLeave-one-reference-out jackknife for R=4 profiles and Ups_geom^D(4; R_int)")
    for t in ("0.2", "0.115", "0.07"):
        sc, sb = stats[f"T{t}_R4"], stats[f"bulk_{t}"]
        dqc0 = pooled_dQ_asym(sc["meta"], sc["rows"])
        dqb0 = pooled_dQ_asym(sb["meta"], sb["rows"])
        ri0, far0 = radial_stats(sc["meta"], sc["rows"])
        g0 = (16.0 * sc["e_mean"] * dqc0 - ri0**2 * sb["e_mean"] * dqb0) / (2.0 * ri0)
        ri_jk, far_jk, gc_jk = [], [], []
        for j in range(sc["M"]):
            sub = [sc["rows"][i] for i in range(sc["M"]) if i != j]
            ec = float(np.mean(np.delete(sc["e_arr"], j)))
            dqc = pooled_dQ_asym(sc["meta"], sub)
            ri, far = radial_stats(sc["meta"], sub)
            ri_jk.append(ri)
            far_jk.append(far)
            gc_jk.append((16.0 * ec * dqc - ri**2 * sb["e_mean"] * dqb0) / (2.0 * ri))
        gb_jk = []
        for j in range(sb["M"]):
            sub = [sb["rows"][i] for i in range(sb["M"]) if i != j]
            eb = float(np.mean(np.delete(sb["e_arr"], j)))
            dqb = pooled_dQ_asym(sb["meta"], sub)
            gb_jk.append((16.0 * sc["e_mean"] * dqc0 - ri0**2 * eb * dqb) / (2.0 * ri0))
        se_tot = math.hypot(jk_se(gc_jk), jk_se(gb_jk))
        print(
            f"  T={float(t):.3f}: R_int={ri0:.3f}+/-{jk_se(ri_jk):.3f}  far={far0:.4f}+/-{jk_se(far_jk):.4f}"
            f"  Ups_geom={g0:+.4f}+/-{se_tot:.4f}  /T={g0 / float(t):+.3f}+/-{se_tot / float(t):.3f}"
        )


if __name__ == "__main__":
    main()
