#!/usr/bin/env python3
"""Exact fixed-point strictly internally rigid core S* in 3D contact networks,
plus exact LP unilateral check on S* and rank/tau/QRP verification.

Theorem (fixed-point internal rigidity):
  Define T(S) = largest rigid equivalence class of R[S] (the rigidity matrix of
  the induced contact subgraph on particle set S alone). Since T(S) is a subset
  of S, iterating S_{t+1} = T(S_t) from S_0 = V terminates in finitely many steps
  at a strictly self-contained internally rigid core S* = T(S*), whose OWN
  internal contacts alone eliminate all relative infinitesimal translations
  and rotations (leaving only the rigid-body motions of S*: 3 uniform
  translations for 2D/3D-wrapping clusters in a fixed periodic cell, 4 modes
  Note on shear-blocking vs fixed-cell rigidity:
    Checking `core_size > 0` alone is NOT sufficient for a spanning,
    affine-shear-blocking strict core, because fixed-point pruning can
    terminate on (a) a finite non-spanning rigid body (e.g., a 4-sphere
    sticking tetrahedron K4 with `core_N0 = 6, core_Nss = 0, core_shear_blocked = False`)
    or (b) a fixed-cell-isostatic periodic core (`core_N0 = 3, core_Nss = 0`),
    whose full-row-rank matrix R[S*] contains c_gamma in col(R[S*]) and
    therefore cannot block affine shear without external bracing contacts
    (`core_shear_blocked = False`). A spanning, shear-blocking strict core
    requires `core_shear_blocked == True` (`core_sb == 1`, with `core_N0 == 3`
    and `core_Nss >= 1`).
"""
import glob
import json
import os
import sys
import numpy as np
import scipy.linalg as la

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from analyze_snapshots import load_snapshot
from rigidity3d import analyze_rigidity, prepare_contacts, build_rigidity_matrix
from lp_diag import lp_min_unbalance


def strict_internal_core(pos, radii, L, gamma, contacts, mode="frictional_true",
                         tau=1e-8, eps_rig=1e-6, slip_dirs=None, open_bc=None,
                         run_lp=False, mu=1.0):
    edges, a_bar = prepare_contacts(pos, radii, L, gamma, contacts, mode=mode,
                                    slip_dirs=slip_dirs, open_bc=open_bc)
    if not edges:
        return {"core_size": 0, "core_shear_blocked": False, "global_smax": 0, "trace": []}

    S = set(range(len(pos)))
    trace = []
    global_smax = 0
    final_res = None
    final_c = None

    for it in range(30):
        sub_e = [e for e in edges if e["i"] in S and e["j"] in S]
        if not sub_e:
            trace.append({"iter": it, "in": len(S), "out": 0, "N0": 0, "Nss": 0})
            S = set()
            final_res = None
            break
        sub_c = np.array([[e["i"], e["j"], e["m"][0], e["m"][1], e["m"][2], e["state"]]
                          for e in sub_e], dtype=np.int64)
        r = analyze_rigidity(pos, radii, L, gamma, sub_c, mode=mode, tau=tau,
                             eps_rig=eps_rig, test_cluster_shear=False)
        if not r["clusters"]:
            trace.append({"iter": it, "in": len(S), "out": 0, "N0": r["N0"], "Nss": r["Nss"],
                          "C_net": r["C_net"], "C_ind": r["C_ind"]})
            S = set()
            final_res = r
            break
        top = r["clusters"][0]
        if it == 0:
            global_smax = top["size"]
        newS = set(top["nodes"])
        trace.append({
            "iter": it, "in": len(S), "out": len(newS),
            "N0": r["N0"], "Nss": r["Nss"],
            "C_net": r["C_net"], "C_ind": r["C_ind"],
            "wraps_y": bool(top["wraps_y"]),
            "xy_rank": int(top.get("xy_rank", 0)),
            "wrap_dim": int(top["wrap_dim"]),
            "shear_blocked": bool(r["shear_blocked"]),
            "shear_rel_perp": float(r["shear_rel_perp"]),
            "sv_gap": r["min_sv_gap_at_tau"],
            "max_edge_rig": float(r["max_edge_rig"]),
        })
        if newS == S:
            final_res = r
            final_c = sub_c
            break
        S = newS

    out = {
        "N": len(pos),
        "mode": mode,
        "open_bc": open_bc,
        "global_smax": int(global_smax),
        "core_size": len(S),
        "core_frac": len(S) / len(pos),
        "core_shear_blocked": False,
        "trace": trace,
    }
    if len(S) > 0 and final_res is not None:
        top = final_res["clusters"][0]
        out.update({
            "core_N0": int(final_res["N0"]),
            "core_Nss": int(final_res["Nss"]),
            "core_C_net": float(final_res["C_net"]),
            "core_C_ind": float(final_res["C_ind"]),
            "core_wraps_x": bool(top["wraps_x"]),
            "core_wraps_y": bool(top["wraps_y"]),
            "core_wraps_z": bool(top["wraps_z"]),
            "core_xy_rank": int(top.get("xy_rank", 0)),
            "core_wrap_dim": int(top["wrap_dim"]),
            "core_shear_blocked": bool(final_res["shear_blocked"]),
            "core_shear_rel_perp": float(final_res["shear_rel_perp"]),
            "core_max_edge_rig": float(final_res["max_edge_rig"]),
            "core_sv_gap": final_res["min_sv_gap_at_tau"],
            "core_rank_by_tau": final_res["rank_by_tau"],
        })
        if run_lp and final_c is not None:
            out["core_lp_slide0"] = lp_min_unbalance(
                pos, radii, L, gamma, final_c, mu=mu, mode=mode, sl_cone=False, fl_cone=False
            )
            out["core_lp_static_cone"] = lp_min_unbalance(
                pos, radii, L, gamma, final_c, mu=mu, mode=mode, sl_cone=True, fl_cone=False
            )
    return out


def main():
    paths = []
    for pat in sys.argv[1:]:
        paths.extend(sorted(glob.glob(pat)) or [pat])
    for p in sorted(set(paths)):
        meta, rad, pos, vel, ang, contacts, fn, ft = load_snapshot(p)
        res = strict_internal_core(pos, rad, meta["L"], meta["gamma"], contacts,
                                   mode="frictional_true", run_lp=True, mu=meta["mu_s"])
        res["path"] = p
        res["phi"] = meta["phi"]
        res["eta_r"] = meta["eta_r"]
        print(json.dumps({k: v for k, v in res.items() if k != "trace"}))


if __name__ == "__main__":
    main()
