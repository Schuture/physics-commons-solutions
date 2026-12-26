#!/usr/bin/env python3
"""Post-processing, cross-checks, and diagnostics for PC-007921 runs."""
import glob
import json
import os
import sys
import numpy as np
import scipy.linalg as la

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from analyze_snapshots import load_snapshot
from rigidity3d import (
    analyze_rigidity,
    build_rigidity_matrix,
    k_neighbor_and_cnet_clusters,
    prepare_contacts,
    UnionFind,
)


def summarize_log(log_path, gamma_min=2.0):
    rows = []
    with open(log_path) as f:
        for ln in f:
            ln = ln.strip()
            if not ln or ln.startswith("#"):
                continue
            rows.append(list(map(float, ln.split())))
    if not rows:
        return None
    arr = np.array(rows)
    # cols: step gamma gdot eta_r sig_h sig_c sig_cd sig_cl N_fric N_stick N_slide N_fl max_ov cgE cgF dt
    ss = arr[arr[:, 1] >= gamma_min]
    if len(ss) == 0:
        ss = arr[len(arr)//2:]
    gdot_m = float(np.mean(ss[:, 2]))
    eta_m = float(np.mean(ss[:, 3]))
    # Also harmonic-mean definition used in Mao et al. 2026: sigma / (eta0 * <gdot>)
    eta_from_gdot = float((6.0 * np.pi) / gdot_m) if gdot_m > 0 else float("inf")
    return {
        "n_log": int(len(ss)),
        "gamma_min": float(ss[0, 1]),
        "gamma_max": float(arr[-1, 1]),
        "final_gdot": float(arr[-1, 2]),
        "final_eta_r": float(arr[-1, 3]),
        "mean_gdot": gdot_m,
        "mean_eta_r": eta_m,
        "std_eta_r": float(np.std(ss[:, 3])),
        "eta_r_from_mean_gdot": eta_from_gdot,
        "mean_sigma_con": float(np.mean(ss[:, 5])),
        "mean_N_fric": float(np.mean(ss[:, 8])),
        "mean_N_stick": float(np.mean(ss[:, 9])),
        "mean_N_slide": float(np.mean(ss[:, 10])),
        "mean_N_fl": float(np.mean(ss[:, 11])),
        "max_ov_max": float(np.max(ss[:, 12])),
        "mean_max_ov": float(np.mean(ss[:, 12])),
    }


def proxy_vs_true_overlap(snap_path, tau=1e-8):
    """Exact node-level overlap (precision/recall/IoU) of k>=4, k>=5, C>=6, C>=10, C>=12
    and frictional_all_stick clusters against exact frictional_true rigid clusters.
    """
    meta, rad, pos, vel, ang, contacts, fn, ft_on_i = load_snapshot(snap_path)
    N, L, gamma = meta["N"], meta["L"], meta["gamma"]
    rt = analyze_rigidity(pos, rad, L, gamma, contacts, mode="frictional_true", tau=tau,
                          test_cluster_shear=False)
    ra = analyze_rigidity(pos, rad, L, gamma, contacts, mode="frictional_all_stick", tau=tau,
                          test_cluster_shear=False)
    true_set = set()
    for c in rt["clusters"]:
        true_set.update(c["nodes"])
    astk_set = set()
    for c in ra["clusters"]:
        astk_set.update(c["nodes"])

    edges, _ = prepare_contacts(pos, rad, L, gamma, contacts, mode="frictional_true")
    z = np.zeros(N, dtype=int)
    cnet = np.zeros(N, dtype=int)
    for e in edges:
        z[e["i"]] += 1; z[e["j"]] += 1
        cnet[e["i"]] += e["nrows"]; cnet[e["j"]] += e["nrows"]

    def cluster_node_set(mask):
        sel_e = [e for e in edges if mask[e["i"]] and mask[e["j"]]]
        uf = UnionFind(N)
        for e in sel_e:
            uf.union(e["i"], e["j"])
        grp = {}
        for i in range(N):
            if mask[i]:
                grp.setdefault(uf.find(i), []).append(i)
        out_s = set()
        for nodes in grp.values():
            if len(nodes) >= 2:
                out_s.update(nodes)
        return out_s

    def prf(pred, truth):
        inter = len(pred & truth)
        prec = inter / len(pred) if pred else (1.0 if not truth else 0.0)
        rec = inter / len(truth) if truth else (1.0 if not pred else 0.0)
        iou = inter / len(pred | truth) if (pred | truth) else 1.0
        return {"n_pred": len(pred), "n_true": len(truth), "n_inter": inter,
                "precision": prec, "recall": rec, "iou": iou}

    return {
        "meta": meta,
        "all_stick": prf(astk_set, true_set),
        "k>=4": prf(cluster_node_set(z >= 4), true_set),
        "k>=5": prf(cluster_node_set(z >= 5), true_set),
        "C>=6": prf(cluster_node_set(cnet >= 6), true_set),
        "C>=10": prf(cluster_node_set(cnet >= 10), true_set),
        "C>=12": prf(cluster_node_set(cnet >= 12), true_set),
    }


def cross_check_rank_qrp(snap_path, mode="frictional_true", tau=1e-8):
    """Independent rank cross-check using column-pivoted QR (LAPACK dgeqp3)."""
    meta, rad, pos, vel, ang, contacts, fn, ft_on_i = load_snapshot(snap_path)
    N, L, gamma = meta["N"], meta["L"], meta["gamma"]
    edges, a_bar = prepare_contacts(pos, rad, L, gamma, contacts, mode=mode)
    if not edges:
        return {"svd_rank": 0, "qrp_rank": 0, "match": True}
    active = sorted({e["i"] for e in edges} | {e["j"] for e in edges})
    n2l = {g: l for l, g in enumerate(active)}
    R_sp, _, _ = build_rigidity_matrix(edges, active, n2l, a_bar, L, include_rot=True, normalize_rows=True)
    R_den = R_sp.toarray()
    s = la.svd(R_den, full_matrices=False, compute_uv=False)
    r_svd = int(np.sum(s > tau * s[0])) if len(s) and s[0] > 0 else 0
    # Column-pivoted QR
    Rqr, _ = la.qr(R_den, pivoting=True, mode="r")
    d = np.abs(np.diag(Rqr))
    r_qrp = int(np.sum(d > tau * d[0])) if len(d) and d[0] > 0 else 0
    return {"shape": list(R_den.shape), "svd_rank": r_svd, "qrp_rank": r_qrp,
            "match": (r_svd == r_qrp), "min_diag_pos": float(d[r_qrp-1]) if r_qrp > 0 else 0.0,
            "max_diag_zero": float(d[r_qrp]) if r_qrp < len(d) else 0.0}


def verify_contact_force_balance(snap_path):
    """Check residual of simulation contact force balance ||R^T f_sim|| / ||f_sim||
    (equals hydrodynamic forces; approaches 0 during shear jamming!).
    Also check simulation sigma_con_dir against -(1/V) f_sim^T c_gamma!
    """
    meta, rad, pos, vel, ang, contacts, fn, ft_on_i = load_snapshot(snap_path)
    N, L, gamma = meta["N"], meta["L"], meta["gamma"]
    V = L ** 3
    if len(contacts) == 0:
        return {"resid": 0.0, "sigma_dir_check": 0.0}
    F = np.zeros((N, 3))
    T = np.zeros((N, 3))
    sxy = 0.0
    for c, fni, fti in zip(contacts, fn, ft_on_i):
        i, j, mx, my, mz, st = map(int, c)
        shift = np.array([L * mx + gamma * L * my, L * my, L * mz])
        rij = pos[j] - pos[i] + shift
        d = float(np.linalg.norm(rij))
        n = rij / d
        f_on_i = -fni * n + fti
        F[i] += f_on_i
        F[j] -= f_on_i
        T[i] += np.cross(rad[i] * n, f_on_i)
        T[j] += np.cross(-rad[j] * n, -f_on_i)
        sxy += rij[1] * f_on_i[0] / V
    f_norm = float(np.sqrt(np.sum(fn * fn) + np.sum(ft_on_i * ft_on_i)))
    res_norm = float(np.sqrt(np.sum(F * F) + np.sum(T * T)))
    return {
        "eta_r": meta["eta_r"],
        "arrested": meta["arrested"],
        "force_balance_rel_resid": res_norm / f_norm if f_norm > 0 else 0.0,
        "sigma_con_dir_sim": meta["sigma_con_dir"],
        "sigma_con_dir_recalc": float(sxy),
        "sigma_dir_err": float(abs(sxy - meta["sigma_con_dir"])),
    }


if __name__ == "__main__":
    if len(sys.argv) >= 2:
        p = sys.argv[1]
        print("FORCE BALANCE:", verify_contact_force_balance(p))
        print("QRP CROSS-CHECK:", cross_check_rank_qrp(p))
        print("OVERLAP:", json.dumps(proxy_vs_true_overlap(p), indent=2))
