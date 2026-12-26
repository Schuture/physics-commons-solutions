"""Tight, high-priority convergence suite (one step beyond production) -> results_conv.json."""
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
        {**c, "name": "Conv_Tend_80Tp", "T_end_tp": 80.0, "T_stat_start_tp": 15.0, "n_real": 12, "base_seed": 312000},
        {**c, "name": "Conv_Order_M134_ObsS1", "models": ["M1", "M3", "M4"], "n_real": 12, "base_seed": 301000},
        {**c, "name": "Conv_Order_M1345_ObsS1", "models": ["M1", "M3", "M4", "M5"], "n_real": 6, "T_end_tp": 35.0, "base_seed": 301500},
        {**base_2d, "name": "Conv_ObsS5_nofilter", "kind": "obs", "obs_name": "Obs-S5", "n_real": 12, "base_seed": 315000},
        {**c, "name": "Conv_Grid_160x80_kc3p0", "Nx": 160, "Ny": 80, "k_init_cut": 3.0, "n_real": 12, "base_seed": 303000},
        {**c, "name": "Conv_Grid_192x96_kc3p5", "Nx": 192, "Ny": 96, "k_init_cut": 3.5, "n_real": 6, "base_seed": 304000},
        {**c, "name": "Conv_Domain_16x16", "Lx_lp": 16, "Ly_lp": 16, "Nx": 96, "Ny": 48, "n_real": 12, "base_seed": 305000},
        {**c, "name": "Conv_Domain_32x32", "Lx_lp": 32, "Ly_lp": 32, "Nx": 160, "Ny": 80, "n_real": 12, "base_seed": 306000},
        {**c, "name": "Conv_dt_Tp12", "dt_div": 12, "n_real": 12, "base_seed": 307000},
        {**c, "name": "Conv_dt_Tp40", "dt_div": 40, "n_real": 6, "base_seed": 308000},
        {**c, "name": "Conv_Ta_0", "Ta_tp": 0.0, "n_real": 12, "trans_dt_tp": 0.5, "base_seed": 309000},
        {**c, "name": "Conv_Ta_8", "Ta_tp": 8.0, "T_end_tp": 50.0, "T_stat_start_tp": 24.0, "n_real": 12, "base_seed": 311000},
        {**c, "name": "Conv_DetAmp_ObsS1", "rayleigh_amp": False, "n_real": 12, "base_seed": 313000},
        {**base_2d, "name": "Conv_O2_keep0p995", "kind": "obs", "obs_name": "Obs-S1", "models": ["M1", "O2"], "o2_keep_frac": 0.995, "n_real": 8, "base_seed": 314000},
    ]

    out_path = DIR / "results_conv.json"
    all_out = {"suite": "conv_tight", "workers": WORKERS, "cases": []}
    for cfg in cases:
        res = run_case(cfg, WORKERS)
        all_out["cases"].append(res)
        out_path.write_text(json.dumps(all_out, indent=1))
    print(f"\nSaved {len(all_out['cases'])} cases to {out_path}")


if __name__ == "__main__":
    main()
