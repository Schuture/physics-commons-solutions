"""Resolution and domain checks at the largest fixed-speed estimate.

Read the completed grid. Hold the selected input and its proxy Tn fixed.
Compare the original settings to successive changes of BVP tolerance,
transport sampling, integration interval and radial profile sampling.
These calculations never enter the 23-point extrema.
"""
import json
from pathlib import Path

import numpy as np

import bounce as bn
import model
import transport

HERE = Path(__file__).resolve().parent

# tag, initial radial nodes, z_min*T, z_max*T, initial transport nodes, BVP tolerance
TESTS = (
    ("original", 65, -30., 50., 320, 1e-4),
    ("tolerance", 65, -30., 50., 320, 1e-6),
    ("mesh", 65, -30., 50., 641, 1e-6),
    ("ahead", 65, -30., 80., 881, 1e-6),
    ("domain", 65, -50., 80., 1041, 1e-6),
    ("long", 65, -50., 140., 1521, 1e-6),
    ("longer", 65, -50., 240., 2321, 1e-6),
    ("radial", 129, -50., 80., 1041, 1e-6),
)


def compare(row, speeds, checkpoint=None):
    t = row["Tn_GeV"]
    m, *_ = model.build_cc_g2hdm(row["l2"], row["l4"], row["l5"][0],
                                 row["l7"][0], complex(*row["rho"]))
    pm, _ = m.find_min_1d(t)
    walls = {}
    comparisons = []
    for tag, nr, lo, hi, nz, tol in TESTS:
        if nr not in walls:
            b = bn.solve_bounce_3d(m, t, pm, nr=nr, full_coupled=False)
            if b is None or not b["ok"]:
                raise RuntimeError(f"Transverse fields failed on {nr} nodes")
            walls[nr] = b
        b = walls[nr]
        profile = bn.extract_wall_profile_for_transport(m, b, t, lo, hi, nz)
        data = {"change": tag, "nr": nr, "zT": [lo, hi], "nz": nz, "tol": tol,
                "LwT": b["LwT"], "dtheta": b["dth"], "transport": {}}
        for key, v in speeds.items():
            out = transport.solve_transport_ck(*profile, t, v, tol=tol, sign_flip_positive=False)
            if not out["ok"] or not np.isfinite(out["ratio_obs"]):
                raise RuntimeError(f"{tag}, speed {v}: {out['msg']}")
            if tag == "original":
                np.testing.assert_allclose(out["ratio_obs"], row["YB_ov_obs_vw" + key],
                                           rtol=1e-6, atol=1e-9)
            data["transport"][key] = {k: out[k] for k in ("ok", "nodes", "max_bc", "ratio_obs")}
        comparisons.append(data)
        if checkpoint is not None:
            checkpoint(data)
        print(f"{tag:12s}", *(f"{d['ratio_obs']:+.8f}" for d in data["transport"].values()),
              flush=True)
    return {"pass_id": row["pass_id"], "grid_id": row["grid_id"], "Tn_GeV": t,
            "speeds": speeds, "comparisons": comparisons}


def main():
    s = json.loads((HERE / "nogo_cc_g2hdm.json").read_text())
    speeds = s["speeds"]
    winner = max(s["edm_grid_passing_higgs_jila_bfb"],
                 key=lambda r: max(abs(r["YB_ov_obs_vw"+tag]) for tag in speeds))
    print(f"Fixed grid row {winner['grid_id']}, Tn = {winner['Tn_GeV']:.6f} GeV", flush=True)
    out = compare(winner, speeds)
    (HERE / "scan_sensitivity.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
