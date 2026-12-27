#!/usr/bin/env python3
"""
Standalone fast diagnostic (N=200,000, dt=0.5 yr) testing non-constant
post-2025 radiative feedback weakening (lam -> min(lam + dlam, -0.25)) on
P0_zero_all, contrasting an abrupt post-cessation disappearance of historical
SST pattern effects against the constant-eps two-layer tests in
run_review_analyses.py.

Usage:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
        python3 -u run_feedback_shift_check.py
"""
import json
import os
import sys
import time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_aerosol_nz as rz
import run_sensitivities as rs
import run_review_analyses as rr

DATA_DIR = os.path.join(HERE, "data")
OUT_JSON = os.path.join(HERE, "feedback_shift_outputs.json")


def main():
    t0 = time.time()
    inp = json.load(open(os.path.join(DATA_DIR, "igcc2025_fair_inputs.json")))
    years, base_em = rz.build_emissions_arrays(inp, end_yr=2120)
    prior = rz.sample_prior(200_000, inp["cmip6_2layer_fits"], seed=20261225)
    eb = inp["erf_best"]
    sol_25, vol_25 = float(eb["solar"][-1]), float(eb["volcanic"][-1])

    em_p0, hal_p0, lu_p0, con_p0 = rz.make_pathway_emissions(years, base_em, inp, "P0_zero_all")
    res_p0 = rz.simulate_ensemble(years, em_p0, hal_p0, lu_p0, con_p0, inp, prior, substeps=2)
    w_c2, ess_c2 = rz.compute_weights(res_p0, prior, mode="C2_IGCC2025_full")
    hc = res_p0["hist_cache"]

    results = {}
    for dlam in [0.0, 0.20, 0.40]:
        key = f"dlam_plus_{dlam:.2f}"
        pr_f = {k: v for k, v in prior.items()}
        pr_f["lam"] = np.minimum(prior["lam"] + dlam, -0.25)
        results[key] = {}
        for tag, sf, vf in [("P0_drop", 0.01, 0.0), ("P0_hold", sol_25, vol_25)]:
            rf = rs.run_post2025_coupled(years, em_p0, hal_p0, lu_p0, con_p0, inp, pr_f, hc, sol_fut=sf, vol_fut=vf)
            sd = rr.summarize_thresholds_extended(rf["T_2025"], rf["T_fut_rel"], w_c2, start_yr=2025)
            results[key][tag] = sd
            dp = sd["dT_pk50"]
            print(f"  {key} ({tag}): dTpk={dp['p50']:+.3f}[{dp['p05']:+.3f},{dp['p95']:+.3f}] (w90={dp['p95']-dp['p05']:.3f}) | "
                  f"1.5 pk={100*sd['gt1p5']['pk50']['P_total']:4.1f}%, m20={100*sd['gt1p5']['m20']['P_total']:4.1f}% | "
                  f"2.0 pk50={100*sd['gt2p0']['pk50']['P_total']:5.2f}%, m20={100*sd['gt2p0']['m20']['P_total']:5.2f}%")

    out = {"runtime_sec": float(time.time() - t0), "N": 200_000, "ESS_C2": ess_c2, "feedback_shift": results}
    with open(OUT_JSON, "w") as fp:
        json.dump(out, fp, indent=2)
    print(f"Saved {OUT_JSON} ({os.path.getsize(OUT_JSON)/1024:.1f} KB) in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
