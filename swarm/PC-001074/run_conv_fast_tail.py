"""Fast 2.5-min critical tail convergence checks appended to results_conv.json."""
from __future__ import annotations
import json
import os
import pathlib
import sys

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

sys.path.insert(0, str(pathlib.Path(__file__).parent))
from run_experiments import run_case

DIR = pathlib.Path(__file__).parent
WORKERS = int(os.environ.get("ROGUE_WORKERS", "6"))


def main():
    base_2d = dict(
        Lx_lp=24, Ly_lp=24, Nx=128, Ny=64, k_init_cut=2.5,
        dt_div=20, Ta_tp=4.0, T_end_tp=45.0, T_stat_start_tp=15.0,
        snap_dt_tp=2.5, trans_dt_tp=1.0, row_step=1,
        models=["M1", "M3"], o2_keep_frac=0.98,
    )
    c = dict(base_2d, kind="obs", obs_name="Obs-S1")
    cases = [
        {**base_2d, "name": "Conv_ObsS5_nofilter", "kind": "obs", "obs_name": "Obs-S5", "n_real": 6, "base_seed": 105000},
        {**c, "name": "Conv_Grid_160x80_kc3p0", "Nx": 160, "Ny": 80, "k_init_cut": 3.0, "n_real": 6, "base_seed": 101000},
        {**c, "name": "Conv_dt_Tp12", "dt_div": 12, "n_real": 6, "base_seed": 101000},
        {**c, "name": "Conv_O2_keep0p995", "models": ["M1", "O2"], "o2_keep_frac": 0.995, "n_real": 6, "base_seed": 101000},
    ]

    out_path = DIR / "results_conv.json"
    all_out = json.loads(out_path.read_text()) if out_path.exists() else {"suite": "conv_tight", "workers": WORKERS, "cases": []}
    done = {x["name"] for x in all_out["cases"]}
    for cfg in cases:
        if cfg["name"] in done:
            continue
        res = run_case(cfg, WORKERS)
        all_out["cases"].append(res)
        out_path.write_text(json.dumps(all_out, indent=1))
    print(f"\nTotal saved: {len(all_out['cases'])} cases in {out_path}")


if __name__ == "__main__":
    main()
