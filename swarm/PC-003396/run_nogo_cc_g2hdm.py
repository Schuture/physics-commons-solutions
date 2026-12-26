"""Finite singlet-free CC-g2HDM scan for PC-003396.

Keep the published grid, phase convention, three selection tests and proxy
wall speeds fixed. Re-evaluate every survivor with transport enabled. The
nine named comparisons are separate from the extremum calculation.

    python3 run_nogo_cc_g2hdm.py
    python3 run_nogo_cc_g2hdm.py --point 6   # one-based survivor index
"""
import argparse
from pathlib import Path
import json
import os
import sys
import numpy as np
from scipy.optimize import root_scalar

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import model as mod
import bounce as bn
import edms
import transport as tr


SPEEDS = {"010": 0.10, "030": 0.30, "055": 0.55}


def passes(row):
    return row["ok"] and row["pass_higgs"] and row["pass_jila"] and row["pass_bfb"]


def eval_pure_point(l2, l4, l5, l7, rho, run_ewbg=True):
    """Original fixed-velocity estimator. No dilution or post-transition washout."""
    try:
        m, ms, R, H, LamGW = mod.build_cc_g2hdm(l2, l4, l5, l7, rho)
    except Exception as exc:
        return {"ok": False, "err": str(exc)}
    # Find SM-like eigenstate (largest overlap with h1)
    i_sm = int(np.argmax(np.abs(R[:, 0])))
    kappa_V = float(abs(R[i_sm, 0]))
    de_tot, de_gam, de_Z, _ = edms.compute_de_barr_zee(ms, R, rho)
    # Reproduce the old numerical BFB screen. A sample is not a positivity proof.
    rng = np.random.default_rng(42)
    u = rng.uniform(0, 1, 2000)
    c2, s2 = u, 1.0 - u
    r = rng.uniform(0, 1, 2000)
    phi = rng.uniform(0, 2 * np.pi, 2000)
    z = np.sqrt(c2 * s2) * r * np.exp(1j * phi)
    V4 = (
        0.5 * m.l1 * c2 ** 2
        + 0.5 * m.l2 * s2 ** 2
        + m.l3 * c2 * s2
        + m.l4 * np.abs(z) ** 2
        + (m.l5 * z ** 2).real
        + 2.0 * (m.l6 * c2 * z).real
        + 2.0 * (m.l7 * s2 * z).real
    )
    bfb_min = float(np.min(V4))
    out = {
        "ok": True,
        "l1": float(m.l1),
        "l2": float(l2),
        "l3": float(m.l3),
        "l4": float(l4),
        "l5": [float(complex(l5).real), float(complex(l5).imag)],
        "l6": [float(m.l6.real), float(m.l6.imag)],
        "l7": [float(complex(l7).real), float(complex(l7).imag)],
        "rho": [float(complex(rho).real), float(complex(rho).imag)],
        "mHp_tree_GeV": float(m.v * np.sqrt(m.l3/2)),
        "LamGW_GeV": float(LamGW),
        "masses_GeV": [float(x) for x in ms],
        "R_sm": [float(x) for x in R[i_sm]],
        "kappa_V2": float(kappa_V ** 2),
        "bfb_min": bfb_min,
        "de_BZ_ecm": float(de_tot),
        "de_BZ_gam_ecm": float(de_gam),
        "de_BZ_Z_ecm": float(de_Z),
        "de_ov_JILA": float(abs(de_tot) / edms.LIMIT_DE_JILA2023),
        "pass_higgs": bool(kappa_V ** 2 >= 0.90),
        "pass_jila": bool(abs(de_tot) < edms.LIMIT_DE_JILA2023),
        "pass_bfb": bool(bfb_min > 0.0 and m.l2 > 0.0),
    }
    if not run_ewbg:
        return out
    # Quick Tc, Tn (S3/T = 140)
    lo, hi = 40.0, 140.0
    for _ in range(18):
        mid = 0.5 * (lo + hi)
        if m.find_min_1d(mid)[1] < 0:
            lo = mid
        else:
            hi = mid
    Tc = 0.5 * (lo + hi)

    def s3t(T):
        pm, vm = m.find_min_1d(T)
        if vm >= 0:
            return np.nan
        b = bn.solve_bounce_1d(m, T, pm)
        return np.nan if b is None else b["S3T"]

    Ts = np.linspace(0.55 * Tc, 0.96 * Tc, 11)
    ss = [s3t(T) for T in Ts]
    Tn = None
    for i in range(len(Ts) - 1):
        if np.isfinite(ss[i]) and np.isfinite(ss[i + 1]) and (ss[i] - 140.0) * (ss[i + 1] - 140.0) < 0:
            Tn = float(root_scalar(lambda T: s3t(T) - 140.0, bracket=(Ts[i], Ts[i + 1]), xtol=0.1).root)
            break
    if Tn is None:
        raise RuntimeError(f"No S3/T = 140 bracket for {(l2,l4,l5,l7,rho)}")
    pm, _ = m.find_min_1d(Tn)
    b3 = bn.solve_bounce_3d(m, Tn, pm, nr=65, full_coupled=False)
    if b3 is None or not b3["ok"]:
        raise RuntimeError(f"Transverse solve failed for {(l2,l4,l5,l7,rho)}: "
                           f"{b3 and b3['msg']}")
    out.update({
        "Tc_GeV": float(Tc),
        "Tn_GeV": float(Tn),
        "vn_ov_Tn": float(pm / Tn),
        "LwT": float(b3["LwT"]),
        "dth": float(b3["dth"]),
        "virial_1d": float(b3["virial_1d"]),
        "transverse_ok": bool(b3["ok"]),
        "transport": {},
    })
    wall = bn.extract_wall_profile_for_transport(m, b3, Tn)
    for tag, speed in SPEEDS.items():
        t = tr.solve_transport_ck(*wall, Tn, speed, sign_flip_positive=False)
        if not t["ok"] or not np.isfinite(t["eta_B"]):
            raise RuntimeError(f"Transport failure for {(l2,l4,l5,l7,rho)}, "
                               f"v={speed}: {t['msg']}")
        out[f"YB_vw{tag}"] = float(t["eta_B"])
        out[f"YB_ov_obs_vw{tag}"] = float(t["ratio_obs"])
        out["transport"][tag] = {k: t[k] for k in ("ok", "nodes", "max_bc")}
    return out


def grid_inputs():
    for l2 in (0.5, 1.0):
        for l4 in (0.0, -1.0, -1.5, -2.0, -2.5):
            for l7 in (0.0, 0.03, 0.1, 0.2, 0.5, 1.0):
                for r in (0.2, 0.5):
                    # Only the nondegenerate l7 = 0 rows use the pi/4 phase.
                    rho = r * np.exp(1j*np.pi/4) if l4 != 0 and l7 == 0 else r * 1j
                    yield l2, l4, l4, l7, rho


def screen():
    """Store enough to recheck all 120 decisions, including rejected rows."""
    cuts, survivors = [], []
    for i, point in enumerate(grid_inputs(), start=1):
        row = eval_pure_point(*point, run_ewbg=False)
        if not row["ok"]:
            raise RuntimeError(f"Grid row {i} failed: {row['err']}")
        row["grid_id"] = i
        if passes(row):
            survivors.append((i, point))
        cuts.append(row)
    if (len(cuts), len(survivors)) != (120, 23):
        raise RuntimeError(f"Selection changed: {len(cuts)} inputs, {len(survivors)} pass")
    return cuts, survivors


def transport_row(index, grid_id, point):
    row = eval_pure_point(*point, run_ewbg=True)
    if not passes(row):
        raise RuntimeError(f"Inconsistent selection on grid row {grid_id}")
    row.update({"pass_id": index, "grid_id": grid_id})
    print(f"Survivor {index:2d} (grid {grid_id:3d})   " +
          "  ".join(f"{row['YB_ov_obs_vw'+tag]:+.9g}" for tag in SPEEDS), flush=True)
    return row


def named_comparisons(cache):
    """Original illustrations, some outside the grid and/or failing a cut."""
    ewbg_cfgs = [
        ("BM_l7_1p2", 1.0, 0.0, 0.0, 1.2, 0.4j),
        ("BM_l7_0p5", 0.8, 0.0, 0.0, 0.5, 0.5j),
        ("BM_jila_l7_0p03", 0.5, 0.0, 0.0, 0.03, 0.5j),
        ("BM_jila_l7_0p02", 0.5, 0.0, 0.0, 0.02, 0.5j),
        ("BM_cust_m1p5_l7_0", 0.8, -1.5, -1.5, 0.0, 0.4 * np.exp(1j * np.pi / 4.0)),
        ("BM_cust_m2p0_l7_0p2", 0.8, -2.0, -2.0, 0.2, 0.4j),
        ("BM_cust_m2p0_l7_0p02", 0.8, -2.0, -2.0, 0.02, 0.5j),
        ("BM_cust_m2p5_l7_0", 0.8, -2.5, -2.5, 0.0, 0.5 * np.exp(1j * np.pi / 4.0)),
        ("BM_cust_m2p5_l7_0p1", 0.8, -2.5, -2.5, 0.1, 0.5j),
    ]
    results = []
    for name, *params in ewbg_cfgs:
        point = tuple(params)
        row = cache.get(point)
        if row is None:
            row = eval_pure_point(*point, run_ewbg=True)
        results.append(dict(row, name=name))
        print(f"Comparison {name}", flush=True)
    return results


def maxima(rows):
    peaks = {}
    for tag, speed in SPEEDS.items():
        field = "YB_ov_obs_vw" + tag
        best = max(rows, key=lambda r: abs(r[field]))
        peaks[tag] = {
            "speed": speed, "grid_id": best["grid_id"], "pass_id": best["pass_id"],
            "YB": best["YB_vw"+tag], "ratio": best[field], "abs_ratio": abs(best[field]),
        }
    return peaks


def assemble(cuts, rows, comparisons):
    selected = [r["grid_id"] for r in cuts if passes(r)]
    if [r["grid_id"] for r in rows] != selected or len(set(selected)) != 23:
        raise ValueError("Missing, duplicate or out-of-order passing points")
    peaks = maxima(rows)
    return {
        "scope": "Singlet-free fixed-speed estimates at 1D S3/T ~ 140. No percolation, computed speeds, reheating, washout or dilution in this grid.",
        "scan_size": len(cuts),
        "n_pass_higgs_jila_bfb": len(rows),
        "YB_obs": tr.ETA_B_OBS,
        "speeds": SPEEDS,
        "n_transport_passing": len(rows) * len(SPEEDS),
        "max_Im_l7rho_passing_JILA_Higgs_BFB": max(
            abs((complex(*r["l7"]) * complex(*r["rho"])).imag) for r in rows),
        "max_abs_YB_ov_obs_by_speed": peaks,
        "max_abs_YB_ov_obs": max(p["abs_ratio"] for p in peaks.values()),
        "edm_grid_passing_higgs_jila_bfb": rows,
        "edm_grid": cuts,
        "ewbg_benchmarks": comparisons,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--point", type=int, choices=range(1, 24),
                        help="run only this survivor and print it without changing the file")
    args = parser.parse_args()
    cuts, survivors = screen()
    print(f"{len(cuts)} grid points, {len(survivors)} pass. Signed YB / YB_obs at "
          "0.10, 0.30, 0.55", flush=True)
    if args.point is not None:
        print(json.dumps(transport_row(args.point, *survivors[args.point-1]),
                         indent=2, allow_nan=False))
        return

    rows = [transport_row(j, i, p) for j, (i, p) in enumerate(survivors, 1)]
    cache = {point: row for (_, point), row in zip(survivors, rows)}
    out = assemble(cuts, rows, named_comparisons(cache))
    path = Path(HERE) / "nogo_cc_g2hdm.json"
    path.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    print(f"Saved {path.name}, grid maximum |YB| / YB_obs = {out['max_abs_YB_ov_obs']:.9g}")


if __name__ == "__main__":
    main()
