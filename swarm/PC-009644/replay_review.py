#!/usr/bin/env python3
"""Optional raw-data replays of the contrasts in the review, on one CPU.

Compile the C++ programs in PC_WORK first (see README). Compare with the
compact results without replacing them. No unrelated perturbation trials.
"""
import argparse
import json
import os
from pathlib import Path
import shutil

for env_key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[env_key] = "1"

import numpy as np
import analyze_transfer as at
from project_paths import RESULTS
from run_experiments import length_convergence, run_sim
from run_lif2d import analyze_lif, run_lif
from run_partE_followup import negative_lag_runs


def load(name):
    return json.loads(Path(RESULTS, name + ".json").read_text())


def check_fit(tag, new, saved):
    """Compare raw fits as well as their derived statistics, including gaps."""
    keys = ("n_aval", "alpha", "tau", "n_gamma_D", "gamma_fit", "gamma_pred", "dcc")
    for key in keys:
        assert (key in new) == (key in saved), (tag, key)
        if key in new:
            np.testing.assert_allclose(new[key], saved[key], rtol=2e-6, atol=2e-7,
                                       equal_nan=True, err_msg=f"{tag} / {key}")


def replay_e2():
    data = load("partE_followup")
    for key, runs in zip(("thm2b_xcorr", "thm2b_xcorr_steady"), negative_lag_runs()):
        check_e2(data[key], runs)
        print(f"Reproduced {key}, both filters and all three spike readouts.", flush=True)


def check_e2(rows, regenerated):
    assert len(rows) == len(regenerated) == 5
    for old, new in zip(rows, regenerated):
        assert old["m"] == new["m"]
        for filt in ("syn_40", "bp_causal_4_40"):
            for spikes in ("pop_A", "raster64", "sub_640"):
                for key in ("xc_m1", "xc_0", "xc_p1", "mr_neg"):
                    np.testing.assert_allclose(new[filt][spikes][key], old[filt][spikes][key],
                                               rtol=2e-6, atol=2e-7,
                                               err_msg=f"{old['m']} {filt} {spikes} {key}")


def replay_a():
    """Regenerate all four series in Fig. 2B and the m=0.95 seed 41 sweep."""
    base = "bp_0.1_200__peak_exc__3.0__4ms"
    for row in load("partA_msweep"):
        tag, mt = row["tag"], row["meta"]
        out = run_sim("replay_" + tag, [
            "--mode", "lattice", "--Lg", "200", "--m", str(mt["m_target"]),
            "--rate", "1.0", "--dt", "2.0", "--T", "150000", "--burn", "5000",
            "--run_perturb", "0", "--seed", str(mt["seed"]),
        ])
        try:
            run = at.load_run(out)
            grid = run["raster64"].sum(axis=1)
            fit = at.avalanche_metrics(*at.extract_avalanches_from_counts(grid, bin_factor=2))
            check_fit(tag + "/grid", fit, row["spikes"]["raster64_grid"]["aval_4ms"])
            for kernel in ("no_overlap", "screened_0.50", "unscreened_1r"):
                kid = mt["kern_names"].index(kernel)
                V = run["lfp_full"][mt["full_kids"].index(kid)].astype(float)
                sweep = tag == "A_m0.950_s41" and kernel == "unscreened_1r"
                bp = at.apply_filter_1d(V, "bp_0.1_200")
                for key, saved in row["lfp_thr"][kernel].items():
                    if key != base and not sweep:
                        continue
                    filt, method, threshold, width = key.split("__")
                    filtered = bp if filt == "bp_0.1_200" else at.apply_filter_1d(V, filt)
                    counts = at.lfp_to_events(filtered, float(threshold), method).sum(axis=1)
                    bf = saved["bf_isi"] if width == "meanISI" else int(width[:-2]) // 2
                    fit = at.avalanche_metrics(*at.extract_avalanches_from_counts(counts, bin_factor=bf))
                    check_fit(f"{tag}/{kernel}/{key}", fit, saved)
            del run
        finally:
            shutil.rmtree(out)
    print("Reproduced the Fig. 2B fits and seed 41 field sensitivity sweep.", flush=True)


def replay_controls(part):
    """Check the paired 4 ms comparisons in B and C1, saving only 1/r channels."""
    if part == "B":
        data = load("partB_controls")
        groups = {k: data[k] for k in ("full_span", "dE_sweep", "low_rate", "quenched_rg")}
    else:
        groups = {"L_conv": load("partC_convergence")["L_conv"]}
    base = "bp_0.1_200__peak_exc__3.0__4ms"
    for group, rows in groups.items():
        for i, row in enumerate(rows):
            tag = f"{group}_{i}"
            mt = row["meta"]
            kid = mt["kern_names"].index("unscreened_1r")
            out = run_sim("replay_" + tag, [
                "--mode", mt["mode"], "--Lg", str(mt["Lg"]), "--m", str(mt["m_target"]),
                "--rate", str(mt["rate_hz"]), "--dt", str(mt["dt_ms"]),
                "--T", str(mt["T_steps"]), "--burn", str(mt["T_burn"]),
                "--dE", str(mt["dE_mm"]), "--array_span", mt["array_span"], "--K_rg", "1000",
                "--save_kernels_idx", str(kid), "--run_perturb", "0", "--seed", str(mt["seed"]),
            ])
            try:
                run = at.load_run(out)
                assert run["meta"]["full_kids"] == [kid]
                x = run["lfp_full"][0].astype(float)
                filtered = at.apply_filter_1d(x, "bp_0.1_200", dt_ms=mt["dt_ms"])
                events = at.lfp_to_events(filtered, theta=3.0, method="peak_exc").sum(axis=1)
                random = run["sub_counts"][:, mt["sub_sizes"].index(64)]
                grid = run["raster64"].sum(axis=1)
                for name, trace, limit, saved in [
                    ("field", events, 25, row["lfp_thr"]["unscreened_1r"][base]),
                    ("grid", grid, 25, row["spikes"]["raster64_grid"]["aval_4ms"]),
                    ("random", random, 30, row["spikes"]["sub_64"]["aval_4ms"]),
                ]:
                    sample = at.extract_avalanches_from_counts(trace, bin_factor=2)
                    fit = at.avalanche_metrics(*sample, d_range=(2, limit))
                    check_fit(f"{tag}/{name}", fit, saved)
                del run, x, filtered
            finally:
                shutil.rmtree(out)
        print(f"Reproduced {len(rows)} paired settings in {group}.", flush=True)


def replay_c2():
    saved = load("partC_convergence")["T_conv"]
    rows = length_convergence()
    assert len(saved) == len(rows) == 10
    for old, new in zip(saved, rows):
        assert old["m"] == new["m"] and old["T_steps"] == new["T_steps"]
        for key in ("spk_aval_", "lfp_aval_"):
            def subset(r):
                return {k[len(key):]: v for k, v in r.items() if k.startswith(key)}
            check_fit(f"C2/{old['m']}/{old['T_steps']}/{key}", subset(new), subset(old))
    print("Reproduced ten paired C2 prefixes.", flush=True)


def replay_d():
    for row in load("partD_lif2d"):
        tag, mt = row["tag"], row["meta"]
        out = run_lif("replay_" + tag, [
            "--Lg", "100", "--JE", str(mt["JE"]), "--g", str(mt["g_inh"]),
            "--rate_ext", str(mt["rate_ext"]), "--J_ext", str(mt["J_ext"]),
            "--dt", str(mt["dt_ms"]), "--T_ms", str(mt["n_rec"] * mt["dt_rec_ms"]),
            "--burn_ms", "2000", "--run_perturb", "0", "--seed", str(mt["seed"]),
        ])
        try:
            fresh = analyze_lif(out)
            for key in ("aval_4ms", "aval_meanISI"):
                check_fit(f"{tag}/grid/{key}", fresh["spikes"]["raster64"][key],
                          row["spikes"]["raster64"][key])
            for proxy, kernels in row["lfp_thr"].items():
                for kernel, settings in kernels.items():
                    for key, old in settings.items():
                        check_fit(f"{tag}/{proxy}/{kernel}/{key}",
                                  fresh["lfp_thr"][proxy][kernel][key], old)
        finally:
            shutil.rmtree(out)
    print("Reproduced all Part D avalanche fits.", flush=True)


if __name__ == "__main__":
    options = {"A": replay_a, "B": lambda: replay_controls("B"),
               "C1": lambda: replay_controls("C1"), "C2": replay_c2,
               "D": replay_d, "E2": replay_e2}
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("parts", nargs="+", choices=options)
    for part in parser.parse_args().parts:
        options[part]()
