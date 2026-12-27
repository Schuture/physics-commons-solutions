"""Generate independent octet ensembles, with no hard-event cache between runs.

Each batch contains independent p, Au(1), Au(0.5) samples. The two ratios
use the *identical* proton sample in that batch. Output is before shape
normalization so that a delete-one-batch analysis can recompute everything.
"""
import argparse
import json
from pathlib import Path
from time import monotonic

import numpy as np

import pythia_nec_study as gen
from study_config import CENTRAL, CONFIGS, DESIGN, TARGETS, OBS, FINE, edges, seeds

HERE = Path(__file__).resolve().parent
OUT = HERE / "replicas"


def check_settings():
    """Query the initialized generator using the same constructor as the replicas."""
    keys = ("StringZ:aLund", "StringZ:bLund", "StringPT:sigma", "TimeShower:pTmin")
    print(*keys)
    for tune, expected in (("monash", (0.68, 0.98, 0.335, 0.5)),
                           ("hard", (0.30, 1.50, 0.25, 0.5)),
                           ("soft", (1.00, 0.60, 0.50, 0.5))):
        py = gen.make_pythia(seed=123, tune=tune)
        actual = [py.settings.parm(k) for k in keys]
        print(tune, *actual)
        np.testing.assert_allclose(actual, expected, atol=1.e-12, rtol=0.)


def run_sample(site_id, ib, it, tune, n, config, tab, central):
    # Positive distinct Pythia seeds well below 900,000,000.
    np_seed, seed = seeds(site_id, ib, it)
    py = gen.make_pythia(seed=seed, tune=tune)
    _, sqs, xb, q2, xgmax = config
    res = gen.run_event_sample(np.random.default_rng(np_seed), py, tab,
                               q2, xb, sqs**2, n, x_g_max=xgmax,
                               color_mode="octet", cache_tag=None,
                               band_edges=edges(config[0]))
    if res["n_done"] + res["n_failed"] != n or res["n_done"] == 0:
        raise RuntimeError(f"Incomplete octet sample for seed {seed}")
    record = {k: res[k] for k in ("n_done", "n_failed", "ess_pool", "ess_e0",
                                   "frac_xg_clipped", "max_ep_rel_err",
                                   "pool_hard_th2_sigma", "det_hard_EQ2_bands")}
    record.update(numpy_seed=np_seed, pythia_seed=seed,
                  bands={k: res["th2_sigma"][k] for k in OBS},
                  counts={k: res["counts"][k] for k in OBS})
    if central:
        record["fine"] = {k: res["fine_" + k] for k in FINE}
    return record


def run_group(name, resume=False, stop_after=None):
    start = monotonic()
    site_id, tag, tune, nb, n = DESIGN[name]
    config = next(c for c in CONFIGS if c[0] == tag)
    _, sqs, xb, q2, xgmax = config
    design = dict(name=name, point=tag, tune=tune, sqrt_s=sqs, xB=xb, Q2=q2,
                  xg_max=xgmax, n_batches=nb, n_each=n, n_pool=max(300000, 10*n),
                  band_edges=edges(tag).tolist())
    if tag == CENTRAL:
        design["fine_edges"] = np.geomspace(0.10, 1., 9).tolist()
    data = {"design": design, "batches": []}
    OUT.mkdir(exist_ok=True)
    tables = (gen._Fp_asc, gen._Fau10_asc, gen._Fau05_asc)
    path = OUT / (name + ".json")
    checkpt = path.with_suffix(".partial")
    if resume and (checkpt.exists() or path.exists()):
        existing = json.loads((checkpt if checkpt.exists() else path).read_text())
        if design != existing["design"]:
            raise ValueError(f"Changed design for {name}, rerun without --resume")
        data = existing
    last = min(nb, stop_after) if stop_after is not None else nb
    for ib in range(len(data["batches"]), last):
        batch = {key: run_sample(site_id, ib, j, tune, n, config, tab, tag == CENTRAL)
                 for j, (key, tab) in enumerate(zip(TARGETS, tables))}
        data["batches"].append(batch)
        temp = path.with_suffix(".tmp")
        temp.write_text(json.dumps(data, allow_nan=False, separators=(",", ":")) + "\n")
        temp.replace(checkpt)
        print(f"{name}: {ib+1}/{nb} ({monotonic()-start:.1f}s)", flush=True)
    if len(data["batches"]) == nb and checkpt.exists():
        checkpt.replace(path)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-settings", action="store_true", help="Print and check Lund and shower parameters, then exit.")
    parser.add_argument("--resume", action="store_true", help="Reuse this design's completed batches.")
    parser.add_argument("--stop-after", type=int, help="Limit batches per group for a partial diagnostic.")
    parser.add_argument("groups", nargs="*", help=f"Default all. Choose from {list(DESIGN)}")
    args = parser.parse_args()
    if args.check_settings:
        check_settings()
        raise SystemExit(0)
    for group in args.groups or DESIGN:
        run_group(group, args.resume, args.stop_after)
