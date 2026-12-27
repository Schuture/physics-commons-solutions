"""
Part B: Protocol-Robust Empirical Analysis Across 17 Real Longitudinal / Multi-Size
Network Families Covering All Five Domains (Technological, Informational, Social,
Biological, Transportation) for PC-007796.

For each family:
  1. Longitudinal / multi-size single-snapshot CSN MLE + Vuong LRTs (PL vs Exp, TPL, LogNorm, Weibull)
     + fitted TPL cutoff k_c^{TPL}(N) tracking across all snapshots.
  2. True physical growth / multi-size FSS:
     - Edge densification E ~ N^beta (<k> ~ N^{beta-1})
     - Moment-ratio exponents d_phys (vs N), dE_phys (vs E), Z_ddE_phys
     - Densification-controlled normalized-degree exponent d_norm (k/<k> vs N)
     - Tail quantile exponents d_kmax, d_k999, d_kmax_norm
     - Physical Houdayer-Hartmann collapse S_phys & dimensionless rmse_phys (fixed-d & free-2D)
     - Convergence check (dropping largest snapshot) & kmin sensitivity (kmin vs 2*kmin)
  3. Serafino subsample FSS on BOTH an early snapshot (N1) and the largest snapshot (N_max):
     - Induced subgraph (pruned n*, E* AND raw n, E)
     - Random edge subsampling & degree-sequence sampling on largest snapshot
     - Direct verification of Theorem 2: d_sub vs -1/(gamma+1) and dE_sub vs -min(1/(gamma+1), 1/2)
  4. Direct Out-of-Sample Tail Extrapolation Test (N1 -> N_max):
     - Extrapolate early snapshot G(N1) subsample collapse to predict G(N_max) degree tail
     - Quantify errors vs actual G(N_max) and compare against static null (d=0).
"""

import json
import math
import os
import sys
import time
import numpy as np
from scipy import stats
from scipy.sparse import csr_matrix

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import core_fss

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE_DIR, "data")
RES_DIR = os.path.join(BASE_DIR, "results")
os.makedirs(RES_DIR, exist_ok=True)


def pairs_to_csr(u, v, N):
    rows = np.concatenate([u.astype(np.int64), v.astype(np.int64)])
    cols = np.concatenate([v.astype(np.int64), u.astype(np.int64)])
    data = np.ones(len(rows), dtype=np.int8)
    return csr_matrix((data, (rows, cols)), shape=(N, N))


def analyze_family(fid, meta):
    t0 = time.time()
    deg_npz = np.load(os.path.join(DATA_DIR, f"{fid}_degrees.npz"))
    edge_path = os.path.join(DATA_DIR, f"{fid}_edges.npz")
    edge_npz = np.load(edge_path) if os.path.exists(edge_path) else None

    snaps = []
    lrt_series = []
    for sm in meta["snapshots"]:
        idx = sm["idx"]
        deg = deg_npz[f"deg_{idx}"].astype(np.int64)
        snaps.append({"label": sm["label"], "idx": idx, "degrees": deg})
        # Run full CSN + Vuong LRTs on every snapshot
        csn = core_fss.full_csn_and_lrt(deg, min_tail=20)
        lrt_series.append({
            "idx": idx, "label": sm["label"],
            "N": csn["N"], "E": csn["E"], "kmean": csn["kmean"], "kmax": csn["kmax"],
            "kmin": csn["kmin"], "n_tail": csn["n_tail"],
            "alpha": csn["alpha"], "gamma": csn["gamma"], "ks_D": csn["ks_D"],
            "tpl_alpha": csn["tpl_alpha"], "tpl_kc": csn["tpl_kc"],
            "ln_mu": csn["ln_mu"], "ln_sigma": csn["ln_sigma"],
            "weib_a": csn["weib_a"], "weib_b": csn["weib_b"],
            "R_exp": csn["lrts"]["pl_vs_exp"]["R"], "p_exp": csn["lrts"]["pl_vs_exp"]["p"],
            "R_tpl": csn["lrts"]["pl_vs_tpl"]["R"], "p_tpl": csn["lrts"]["pl_vs_tpl"]["p"],
            "R_ln": csn["lrts"]["pl_vs_lognorm"]["R"], "p_ln": csn["lrts"]["pl_vs_lognorm"]["p"],
            "R_weib": csn["lrts"]["pl_vs_weibull"]["R"], "p_weib": csn["lrts"]["pl_vs_weibull"]["p"],
        })

    # Choose reference kmin & gamma from largest snapshot (or median kmin if largest kmin is too big for smallest snap)
    largest_csn = lrt_series[-1]
    kmin_ref = largest_csn["kmin"]
    gamma_ref = largest_csn["gamma"]
    # Ensure at least 4 snapshots have >= 15 nodes with k >= kmin_ref; if not, step kmin down gently
    n_valid = sum(1 for s in snaps if np.sum(s["degrees"] >= kmin_ref) >= 15)
    if n_valid < min(4, len(snaps)):
        # Use median kmin across snapshots
        kmin_med = int(np.median([r["kmin"] for r in lrt_series]))
        if sum(1 for s in snaps if np.sum(s["degrees"] >= kmin_med) >= 15) > n_valid:
            kmin_ref = kmin_med
        # Still check if road network (tiny kmax ~ 6-12): use kmin=3
        if sum(1 for s in snaps if np.sum(s["degrees"] >= kmin_ref) >= 15) < min(3, len(snaps)):
            kmin_ref = min(3, int(np.min([r["kmin"] for r in lrt_series])))

    # Filter to snapshots with at least 15 tail nodes for physical FSS
    phys_snaps = [s for s in snaps if np.sum(s["degrees"] >= kmin_ref) >= 15]
    if len(phys_snaps) < 3:
        phys_snaps = snaps

    phys = core_fss.run_physical_fss(phys_snaps, kmin_fixed=kmin_ref, gamma_ref=gamma_ref)

    # Sensitivity check: physical FSS at 2*kmin_ref (when feasible)
    phys_kmin2x = None
    km2 = max(kmin_ref + 2, 2 * kmin_ref)
    if sum(1 for s in snaps if np.sum(s["degrees"] >= km2) >= 15) >= 4:
        p2 = core_fss.run_physical_fss([s for s in snaps if np.sum(s["degrees"] >= km2) >= 15],
                                       kmin_fixed=km2, gamma_ref=gamma_ref)
        phys_kmin2x = {
            "kmin": int(km2), "d_phys": p2["d_phys"], "d_phys_err": p2["d_phys_err"],
            "d_norm": p2["d_norm"], "S_phys_fixed": p2["S_phys_fixed"], "rmse_phys_fixed": p2["rmse_phys_fixed"],
        }

    # Track fitted TPL cutoff k_c^{TPL}(N) scaling across snapshots where k_c^{TPL} is finite & meaningful (< 5*kmax)
    tpl_Ns, tpl_kcs = [], []
    for r in lrt_series:
        if np.isfinite(r["tpl_kc"]) and 2.0 < r["tpl_kc"] < 5.0 * r["kmax"]:
            tpl_Ns.append(r["N"])
            tpl_kcs.append(r["tpl_kc"])
    if len(tpl_Ns) >= 3:
        reg_tpl = stats.linregress(np.log(tpl_Ns), np.log(tpl_kcs))
        d_tpl_kc = -float(reg_tpl.slope)
        d_tpl_kc_err = float(reg_tpl.stderr)
    else:
        d_tpl_kc, d_tpl_kc_err = np.nan, np.nan

    # Subsample FSS on saved representative snapshots (early N1 and largest available N_late)
    sub_results = {}
    saved_idxs = meta.get("saved_edge_indices", [])
    if edge_npz is not None and saved_idxs:
        for s_idx in saved_idxs:
            if f"u_{s_idx}" not in edge_npz:
                continue
            deg = deg_npz[f"deg_{s_idx}"].astype(np.int64)
            u = edge_npz[f"u_{s_idx}"]
            v = edge_npz[f"v_{s_idx}"]
            N_s = len(deg)
            A = pairs_to_csr(u, v, N_s)
            csn_s = lrt_series[s_idx]
            # Use exact CSN kmin of this snapshot (Serafino's exact Step 1!)
            n_col = 100 if N_s <= 100000 else 50
            n_mom = 40 if N_s <= 100000 else 20
            sub_ind = core_fss.run_subsample_fss(
                A, csn_s["kmin"], csn_s["gamma"], protocol="induced",
                n_ens_collapse=n_col, n_ens_moments=n_mom, n_q_moments=16, seed=42 + s_idx
            )
            entry = {k: val for k, val in sub_ind.items() if not k.startswith("curves_")}
            entry["label"] = csn_s["label"]
            entry["idx"] = int(s_idx)

            # On the largest saved snapshot, also test edge & node_deg protocols + fixed kmin_ref!
            if s_idx == saved_idxs[-1]:
                sub_edge = core_fss.run_subsample_fss(
                    A, csn_s["kmin"], csn_s["gamma"], protocol="edge",
                    n_ens_collapse=min(60, n_col), n_ens_moments=min(30, n_mom), n_q_moments=16, seed=142 + s_idx
                )
                sub_ndeg = core_fss.run_subsample_fss(
                    A, csn_s["kmin"], csn_s["gamma"], protocol="node_deg",
                    n_ens_collapse=min(60, n_col), n_ens_moments=min(30, n_mom), n_q_moments=16, seed=242 + s_idx
                )
                entry["edge_protocol"] = {
                    "d_pruned": sub_edge["d_pruned"], "dE_pruned": sub_edge["dE_pruned"],
                    "d_raw": sub_edge["d_raw"], "dE_raw": sub_edge["dE_raw"],
                    "S_pruned": sub_edge["S_pruned"], "serafino_class": sub_edge["serafino_class"],
                }
                entry["node_deg_protocol"] = {
                    "d_pruned": sub_ndeg["d_pruned"], "dE_pruned": sub_ndeg["dE_pruned"],
                    "d_raw": sub_ndeg["d_raw"], "S_pruned": sub_ndeg["S_pruned"],
                    "serafino_class": sub_ndeg["serafino_class"],
                }
                if kmin_ref != csn_s["kmin"]:
                    sub_kref = core_fss.run_subsample_fss(
                        A, kmin_ref, csn_s["gamma"], protocol="induced",
                        n_ens_collapse=min(60, n_col), n_ens_moments=min(30, n_mom), n_q_moments=16, seed=342 + s_idx
                    )
                    entry["at_kmin_ref"] = {
                        "kmin_ref": int(kmin_ref), "d_pruned": sub_kref["d_pruned"],
                        "dE_pruned": sub_kref["dE_pruned"], "d_raw": sub_kref["d_raw"],
                        "S_pruned": sub_kref["S_pruned"], "serafino_class": sub_kref["serafino_class"],
                    }
            sub_results[str(s_idx)] = entry

    # Out-of-sample tail extrapolation: from earliest feasible saved snapshot (N1) -> largest physical snapshot (N_max)
    # Plus mid-to-late sensitivity check from intermediate saved snapshot (when >= 3 edge snapshots exist)
    oos = None
    oos_at_early_kmin = None
    oos_mid_to_late = None
    if sub_results:
        # Pick smallest saved snapshot with feasible subsample FSS and N_max / N1 >= 2.0
        N_max = lrt_series[-1]["N"]
        deg_max = deg_npz[f"deg_{len(snaps)-1}"].astype(np.int64)
        cand_s = sorted(sub_results.values(), key=lambda x: x["N"])
        chosen_early = None
        for sr in cand_s:
            if sr["feasible"] and np.isfinite(sr["d_pruned"]) and N_max / sr["N"] >= 1.8:
                chosen_early = sr
                break
        if chosen_early is None and len(cand_s) >= 1 and cand_s[0]["N"] < N_max and np.isfinite(cand_s[0]["d_pruned"]):
            chosen_early = cand_s[0]
        if chosen_early is not None:
            deg_early = deg_npz[f"deg_{chosen_early['idx']}"].astype(np.int64)
            km_oos = max(chosen_early["kmin"], kmin_ref)
            # Ensure enough nodes in tail of early snapshot
            if np.sum(deg_early >= km_oos) < 20:
                km_oos = chosen_early["kmin"]
            oos = core_fss.out_of_sample_tail_prediction(deg_early, chosen_early, deg_max, km_oos)
            oos["early_label"] = chosen_early["label"]
            oos["late_label"] = lrt_series[-1]["label"]
            oos["kmin_oos"] = int(km_oos)
            oos["early_kmin"] = int(chosen_early["kmin"])
            if km_oos != chosen_early["kmin"]:
                oos_at_early_kmin = core_fss.out_of_sample_tail_prediction(
                    deg_early, chosen_early, deg_max, chosen_early["kmin"]
                )
                oos_at_early_kmin["early_label"] = chosen_early["label"]
                oos_at_early_kmin["late_label"] = lrt_series[-1]["label"]
                oos_at_early_kmin["kmin_oos"] = int(chosen_early["kmin"])
        if len(cand_s) >= 3 and cand_s[1]["N"] < N_max and np.isfinite(cand_s[1]["d_pruned"]):
            mid_sr = cand_s[1]
            if chosen_early is None or mid_sr["idx"] != chosen_early["idx"]:
                deg_mid = deg_npz[f"deg_{mid_sr['idx']}"].astype(np.int64)
                km_mid = max(mid_sr["kmin"], kmin_ref)
                if np.sum(deg_mid >= km_mid) < 20:
                    km_mid = mid_sr["kmin"]
                oos_mid_to_late = core_fss.out_of_sample_tail_prediction(deg_mid, mid_sr, deg_max, km_mid)
                oos_mid_to_late["early_label"] = mid_sr["label"]
                oos_mid_to_late["late_label"] = lrt_series[-1]["label"]
                oos_mid_to_late["kmin_oos"] = int(km_mid)
                oos_mid_to_late["early_kmin"] = int(mid_sr["kmin"])

    # Extract largest-snapshot subsample summary for convenient printing/comparison
    latest_sub = sub_results[str(max(int(k) for k in sub_results.keys()))] if sub_results else None

    # Protocol-robust empirical classification
    d_p = phys["d_phys"]
    d_p_err = phys["d_phys_err"]
    d_n = phys["d_norm"]
    d_km = phys["d_kmax"]
    beta = phys["beta_dens"]
    rmse_p = phys["rmse_phys_fixed"]

    if not np.isfinite(d_p) or (d_p > -0.10) or (abs(d_p) < 2.0 * d_p_err):
        emp_class = "NON_GROWING_CUTOFF"
    elif np.isfinite(d_n) and d_n > -0.05 and beta > 1.10:
        emp_class = "DENSIFICATION_DRIVEN"
    elif np.isfinite(rmse_p) and rmse_p <= 0.18:
        emp_class = "GROWING_CUTOFF_COLLAPSES"
    else:
        emp_class = "GROWING_TAIL_NON_COLLAPSING"

    sub_str = (f"sub d={latest_sub['d_pruned']:+.3f} (th={latest_sub['theory_d_pruned']:+.3f}) "
               f"dE={latest_sub['dE_pruned']:+.3f} S={latest_sub['S_pruned']:.2f} [{latest_sub['serafino_class']}]"
               if latest_sub else "no sub")
    print(f"[{meta['domain']:14s}] {fid:16s} | N:{phys['N_range'][0]:6d}->{phys['N_range'][1]:7d} ({phys['N_ratio']:5.1f}x) "
          f"beta={beta:.2f} | PHYS d={d_p:+.3f}+-{d_p_err:.3f} d_norm={d_n:+.3f} d_kmax={d_km:+.3f} "
          f"rmse={rmse_p:.3f} [{emp_class}] | {sub_str} ({time.time()-t0:.1f}s)", flush=True)

    return {
        "family_id": fid,
        "domain": meta["domain"],
        "growth_type": meta["growth_type"],
        "description": meta["description"],
        "coverage_note": meta["coverage_note"],
        "empirical_class": emp_class,
        "phys_fss": {k: v for k, v in phys.items() if k != "series"},
        "phys_fss_kmin2x": phys_kmin2x,
        "d_tpl_kc": d_tpl_kc,
        "d_tpl_kc_err": d_tpl_kc_err,
        "lrt_series": lrt_series,
        "subsample_fss": sub_results,
        "latest_subsample": latest_sub,
        "oos_prediction": oos,
        "oos_prediction_at_early_kmin": oos_at_early_kmin,
        "oos_prediction_mid_to_late": oos_mid_to_late,
    }


def main():
    t_start = time.time()
    with open(os.path.join(DATA_DIR, "manifest.json")) as f:
        manifest = json.load(f)

    results = {}
    for fid, meta in manifest.items():
        try:
            results[fid] = analyze_family(fid, meta)
        except Exception as e:
            print(f"ERROR on {fid}: {e}", flush=True)
            import traceback
            traceback.print_exc()

    out_path = os.path.join(RES_DIR, "empirical_analysis.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\n=== Saved {out_path} ({len(results)} families) in {time.time()-t_start:.1f}s ===", flush=True)


if __name__ == "__main__":
    main()
