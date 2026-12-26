#!/usr/bin/env python3
"""Load 3D LF-DEM snapshots and run exact rigidity-matrix rank decomposition,
cluster comparison, tau-sensitivity check, and unilateral Coulomb LP check.
"""
import argparse
import glob
import json
import os
import sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rigidity3d import (
    analyze_rigidity,
    k_neighbor_and_cnet_clusters,
    check_unilateral_shear_lp,
)


def load_snapshot(path):
    with open(path) as f:
        lines = [ln.strip() for ln in f if ln.strip()]
    idx = 0
    assert lines[idx].startswith("# N L")
    idx += 1
    hdr = lines[idx].split()
    meta = {
        "path": path,
        "N": int(hdr[0]),
        "L": float(hdr[1]),
        "gamma": float(hdr[2]),
        "step": int(hdr[3]),
        "gdot": float(hdr[4]),
        "eta_r": float(hdr[5]),
        "sigma_hyd": float(hdr[6]),
        "sigma_con": float(hdr[7]),
        "sigma_con_dir": float(hdr[8]),
        "sigma_con_lub": float(hdr[9]),
        "phi": float(hdr[10]),
        "mu_s": float(hdr[11]),
        "mu_r": float(hdr[12]),
        "sigma_tilde": float(hdr[13]),
        "kn_tilde": float(hdr[14]),
        "lub_delta": float(hdr[15]),
        "arrested": int(hdr[16]),
        "gamma_total": float(hdr[17]) if len(hdr) > 17 else float(hdr[2]),
    }
    idx += 1
    assert lines[idx].startswith("# PARTICLES")
    idx += 1
    N = meta["N"]
    rad = np.zeros(N)
    pos = np.zeros((N, 3))
    vel = np.zeros((N, 3))
    ang = np.zeros((N, 3))
    for i in range(N):
        parts = list(map(float, lines[idx + i].split()))
        rad[i] = parts[0]
        pos[i] = parts[1:4]
        vel[i] = parts[4:7]
        ang[i] = parts[7:10]
    idx += N
    chdr = lines[idx].split()
    assert chdr[0] == "#" and chdr[1] == "CONTACTS"
    nc = int(chdr[2].rstrip(":"))
    idx += 1
    contacts = np.zeros((nc, 6), dtype=np.int64)
    fn = np.zeros(nc)
    ft_on_i = np.zeros((nc, 3))
    for k in range(nc):
        parts = lines[idx + k].split()
        contacts[k] = [int(parts[0]), int(parts[1]), int(parts[2]), int(parts[3]), int(parts[4]), int(parts[5])]
        fn[k] = float(parts[6])
        ft_on_i[k] = [float(parts[7]), float(parts[8]), float(parts[9])]
    return meta, rad, pos, vel, ang, contacts, fn, ft_on_i


def analyze_one_snapshot(path, modes=("frictional_true", "frictional_all_stick", "all_true", "frictional_conn"),
                         tau=1e-8, run_lp=True, run_open=True):
    meta, rad, pos, vel, ang, contacts, fn, ft_on_i = load_snapshot(path)
    N = meta["N"]
    L = meta["L"]
    gamma = meta["gamma"]
    # Slip direction on j relative to i: ft_on_i points along slip of j relative to i (force on j is -ft_on_i)
    slip_dirs = ft_on_i.copy()

    # Basic contact counts (including ALL N particles)
    n_fl = int(np.sum(contacts[:, 5] == 1)) if len(contacts) else 0
    n_st = int(np.sum(contacts[:, 5] == 2)) if len(contacts) else 0
    n_sl = int(np.sum(contacts[:, 5] == 3)) if len(contacts) else 0
    out = {
        "meta": meta,
        "counts": {
            "n_contacts": int(len(contacts)),
            "n_fl": n_fl, "n_stick": n_st, "n_slide": n_sl,
            "n_fric": n_st + n_sl,
            "Z_all_particles": 2.0 * len(contacts) / N,
            "Z_fric_particles": 2.0 * (n_st + n_sl) / N,
            "f_fric_contact": float((n_st + n_sl) / len(contacts)) if len(contacts) else 0.0,
            "f_slide_of_fric": float(n_sl / (n_st + n_sl)) if (n_st + n_sl) else 0.0,
        },
        "rigidity": {},
        "rigidity_open_all": {},
        "rigidity_open_y": {},
        "neighbors": {},
        "lp": {},
    }

    for mode in modes:
        r = analyze_rigidity(pos, rad, L, gamma, contacts, mode=mode, tau=tau,
                             slip_dirs=slip_dirs, open_bc=None, test_cluster_shear=True)
        # Drop full node lists for compact JSON
        r_compact = {k: v for k, v in r.items() if k != "clusters"}
        r_compact["top_clusters"] = [
            {k: v for k, v in c.items() if k != "nodes"} for c in r["clusters"][:5]
        ]
        out["rigidity"][mode] = r_compact

    if run_open:
        for mode in ("frictional_true", "frictional_all_stick"):
            if mode not in modes:
                continue
            if out["rigidity"][mode]["s_max"] == 0:
                # Rigidity is monotone under edge deletion: deleting wrap edges keeps s_max = 0.
                for key in ("rigidity_open_all", "rigidity_open_y"):
                    out[key][mode] = {"skipped_zero_periodic": True, "s_max": 0, "Nss": 0, "f_rig_all": 0.0}
                continue
            for obc, key in (("all", "rigidity_open_all"), ("y", "rigidity_open_y")):
                ro = analyze_rigidity(pos, rad, L, gamma, contacts, mode=mode, tau=tau,
                                      slip_dirs=slip_dirs, open_bc=obc, test_cluster_shear=False)
                ro_c = {k: v for k, v in ro.items() if k != "clusters"}
                ro_c["top_clusters"] = [
                    {k: v for k, v in c.items() if k != "nodes"} for c in ro["clusters"][:5]
                ]
                out[key][mode] = ro_c

    # Neighbor / C_net comparisons (note: in 3D, 2*d_f = 12, NOT 6!)
    nb_f = k_neighbor_and_cnet_clusters(
        pos, rad, L, gamma, contacts, k_thresh=4, cnet_thresh=12, network="frictional"
    )
    nb_f5 = k_neighbor_and_cnet_clusters(
        pos, rad, L, gamma, contacts, k_thresh=5, cnet_thresh=10, network="frictional"
    )
    nb_f6 = k_neighbor_and_cnet_clusters(
        pos, rad, L, gamma, contacts, k_thresh=6, cnet_thresh=6, network="frictional"
    )
    nb_f["k>=5"] = nb_f5["k>=5"]
    nb_f["k>=6"] = nb_f6["k>=6"]
    nb_f["C>=10"] = nb_f5["C>=10"]
    nb_f["C>=6"] = nb_f6["C>=6"]
    out["neighbors"]["frictional"] = nb_f
    out["neighbors"]["all"] = k_neighbor_and_cnet_clusters(
        pos, rad, L, gamma, contacts, k_thresh=4, cnet_thresh=12, network="all"
    )

    if run_lp and len(contacts) > 0:
        # Target shear = -1.0 corresponds to positive sigma_xy = -(1/V) f^T c_gamma > 0!
        # Check (a) frictional_true with sliding f_t = 0 (inner & outer),
        #       (b) all_true with sliding f_t = 0 (inner & outer),
        #       (c) frictional static bound (sliding allowed full Coulomb cone)
        for net, label in (("frictional_true", "fric_slide0"), ("all_true", "all_slide0")):
            if net == "frictional_true" and (n_st + n_sl) == 0:
                continue
            out["lp"][label + "_inner"] = check_unilateral_shear_lp(
                pos, rad, L, gamma, contacts, mu=meta["mu_s"], network=net,
                n_gon=16, inner=True, target_shear=-1.0, enforce_sliding_zero_ft=True
            )
            out["lp"][label + "_outer"] = check_unilateral_shear_lp(
                pos, rad, L, gamma, contacts, mu=meta["mu_s"], network=net,
                n_gon=16, inner=False, target_shear=-1.0, enforce_sliding_zero_ft=True
            )
        if (n_st + n_sl) > 0:
            out["lp"]["fric_static_cone_inner"] = check_unilateral_shear_lp(
                pos, rad, L, gamma, contacts, mu=meta["mu_s"], network="frictional_true",
                n_gon=16, inner=True, target_shear=-1.0, enforce_sliding_zero_ft=False
            )
            out["lp"]["fric_static_cone_outer"] = check_unilateral_shear_lp(
                pos, rad, L, gamma, contacts, mu=meta["mu_s"], network="frictional_true",
                n_gon=16, inner=False, target_shear=-1.0, enforce_sliding_zero_ft=False
            )
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("patterns", nargs="+", help="Snapshot file(s) or glob patterns")
    ap.add_argument("--out", default=None, help="Output JSON path")
    ap.add_argument("--tau", type=float, default=1e-8)
    ap.add_argument("--no-lp", action="store_true")
    ap.add_argument("--no-open", action="store_true")
    ap.add_argument("--modes", default="frictional_true,frictional_all_stick,all_true,stick_only,frictional_slip_perp")
    args = ap.parse_args()

    files = []
    for pat in args.patterns:
        matched = sorted(glob.glob(pat))
        files.extend(matched if matched else [pat])
    files = sorted(set(files))
    modes = tuple(args.modes.split(","))

    results = []
    for p in files:
        res = analyze_one_snapshot(p, modes=modes, tau=args.tau, run_lp=not args.no_lp, run_open=not args.no_open)
        m = res["meta"]
        rt = res["rigidity"].get("frictional_true") or res["rigidity"].get(modes[0], {})
        ra = res["rigidity"].get("frictional_all_stick", {})
        nb = res["neighbors"]["frictional"]
        print(
            f"{os.path.basename(p)} | phi={m['phi']:.3f} sig={m['sigma_tilde']:.1f} g={m['gamma']:.2f} "
            f"eta_r={m['eta_r']:.1f} arr={m['arrested']} | "
            f"Nc={res['counts']['n_contacts']} (fl={res['counts']['n_fl']},st={res['counts']['n_stick']},sl={res['counts']['n_slide']}) | "
            f"TRUE: Cnet={rt['C_net']:.2f} Cind={rt['C_ind']:.2f} Nss={rt['Nss']} f_rig={rt['f_rig_all']:.3f} smax={rt['s_max']} "
            f"wy={int(rt['spans_y'])} wxy={int(rt['spans_xy'])} sb={int(rt['shear_blocked'])} sbc={int(rt['has_shear_blocking_cluster'])} | "
            f"ASTK: Nss={ra.get('Nss',0)} f={ra.get('f_rig_all',0):.3f} smax={ra.get('s_max',0)} wy={int(ra.get('spans_y',0))} sb={int(ra.get('shear_blocked',0))} | "
            f"k>=4: smax={nb['k>=4']['s_max']} wy={int(nb['k>=4']['spans_y'])} | "
            f"C>=12: smax={nb['C>=12']['s_max']} wy={int(nb['C>=12']['spans_y'])} | "
            f"LP={int(res['lp'].get('fric_slide0_inner',{}).get('feasible',False))}/"
            f"{int(res['lp'].get('fric_static_cone_inner',{}).get('feasible',False))}"
        )
        results.append(res)

    if args.out:
        os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
        with open(args.out, "w") as f:
            json.dump(results, f, indent=2)


if __name__ == "__main__":
    main()
