"""Focused Suite 2 (JONSWAP directional spread + Obs-S1 L=160 1D) and Suite 3 (convergence)."""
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


def run_suite(cases: list[dict], out_name: str):
    out_path = DIR / out_name
    all_out = {"suite": out_name, "workers": WORKERS, "cases": []}
    for cfg in cases:
        res = run_case(cfg, WORKERS)
        all_out["cases"].append(res)
        out_path.write_text(json.dumps(all_out, indent=1))
    print(f"\nSaved {len(all_out['cases'])} cases to {out_path}")


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "all"

    base_2d = dict(
        Lx_lp=24, Ly_lp=24, Nx=128, Ny=64, k_init_cut=2.5,
        dt_div=20, Ta_tp=4.0, T_end_tp=45.0, T_stat_start_tp=15.0,
        snap_dt_tp=2.5, trans_dt_tp=1.0, row_step=1,
        models=["M1", "O2", "M3"], o2_keep_frac=0.98,
    )
    base_1d = dict(
        Lx_lp=128, Ly_lp=1, Nx=1024, Ny=1, k_init_cut=3.5,
        dt_div=32, Ta_tp=4.0, T_end_tp=45.0, T_stat_start_tp=15.0,
        snap_dt_tp=2.0, trans_dt_tp=1.0, row_step=1,
        models=["M1", "O2", "M2", "M3"], o2_keep_frac=1.0,
    )

    suite2 = [
        {**base_1d, "name": "JON3p3_1D_L128", "kind": "jonswap", "gamma": 3.3, "eps_target": 0.12, "collapse_1d": True, "n_real": 80, "do_free_filter": True, "base_seed": 201000},
        {**base_1d, "name": "Obs-S1_1D_L160", "kind": "obs", "obs_name": "Obs-S1", "Lx_lp": 160, "Nx": 1536, "collapse_1d": True, "n_real": 80, "do_free_filter": True, "base_seed": 210000},
        {**base_2d, "name": "JON3p3_cos400", "kind": "jonswap", "gamma": 3.3, "eps_target": 0.12, "cos_power": 400.0, "Ly_lp": 48, "Ny": 64, "n_real": 32, "do_free_filter": True, "base_seed": 202000},
        {**base_2d, "name": "JON3p3_cos90", "kind": "jonswap", "gamma": 3.3, "eps_target": 0.12, "cos_power": 90.0, "Ly_lp": 36, "Ny": 64, "n_real": 32, "do_free_filter": True, "base_seed": 203000},
        {**base_2d, "name": "JON3p3_cos24", "kind": "jonswap", "gamma": 3.3, "eps_target": 0.12, "cos_power": 24.0, "n_real": 32, "base_seed": 204000},
        {**base_2d, "name": "JON3p3_cos4", "kind": "jonswap", "gamma": 3.3, "eps_target": 0.12, "cos_power": 4.0, "n_real": 32, "do_free_filter": True, "base_seed": 205000},
        # Fedele (2015) transient sign-flip test with Ta=0 (exact initially Gaussian field!)
        {**base_2d, "name": "JON3p3_cos90_Ta0", "kind": "jonswap", "gamma": 3.3, "eps_target": 0.12, "cos_power": 90.0, "Ly_lp": 36, "Ny": 64, "Ta_tp": 0.0, "T_end_tp": 30.0, "T_stat_start_tp": 5.0, "trans_dt_tp": 0.5, "n_real": 32, "base_seed": 208000},
        {**base_2d, "name": "JON3p3_cos4_Ta0", "kind": "jonswap", "gamma": 3.3, "eps_target": 0.12, "cos_power": 4.0, "Ta_tp": 0.0, "T_end_tp": 30.0, "T_stat_start_tp": 5.0, "trans_dt_tp": 0.5, "n_real": 32, "base_seed": 209000},
    ]

    c = dict(base_2d, kind="obs", obs_name="Obs-S1", models=["M1", "M3"])
    suite3 = [
        # 1. HOS Order M=1,2,3,4,5 (CRN paired!)
        {**base_2d, "name": "Conv_Order_M1234_ObsS1", "kind": "obs", "obs_name": "Obs-S1", "models": ["M1", "O2", "M2", "M3", "M4"], "n_real": 18, "base_seed": 301000},
        {**base_2d, "name": "Conv_Order_M134_ObsS2", "kind": "obs", "obs_name": "Obs-S2", "models": ["M1", "M3", "M4"], "n_real": 18, "base_seed": 302000},
        {**base_2d, "name": "Conv_Order_M1345_ObsS1", "kind": "obs", "obs_name": "Obs-S1", "models": ["M1", "M3", "M4", "M5"], "n_real": 8, "T_end_tp": 35.0, "T_stat_start_tp": 15.0, "base_seed": 301500},
        # 2. Grid resolution & k_init_cut: 128x64 (kc=2.5) -> 160x80 (kc=3.0) -> 192x96 (kc=3.5)
        {**c, "name": "Conv_Grid_160x80_kc3p0", "Nx": 160, "Ny": 80, "k_init_cut": 3.0, "n_real": 18, "base_seed": 303000},
        {**c, "name": "Conv_Grid_192x96_kc3p5", "Nx": 192, "Ny": 96, "k_init_cut": 3.5, "n_real": 12, "base_seed": 304000},
        # 3. Domain size: 16x16 -> 24x24 -> 32x32
        {**c, "name": "Conv_Domain_16x16", "Lx_lp": 16, "Ly_lp": 16, "Nx": 96, "Ny": 48, "n_real": 24, "base_seed": 305000},
        {**c, "name": "Conv_Domain_32x32", "Lx_lp": 32, "Ly_lp": 32, "Nx": 160, "Ny": 80, "n_real": 16, "base_seed": 306000},
        # 4. Time step dt: Tp/12 -> Tp/20 -> Tp/40
        {**c, "name": "Conv_dt_Tp12", "dt_div": 12, "n_real": 24, "base_seed": 307000},
        {**c, "name": "Conv_dt_Tp40", "dt_div": 40, "n_real": 12, "base_seed": 308000},
        # 5. Dommermuth relaxation Ta: 0, 4, 8 Tp
        {**c, "name": "Conv_Ta_0", "Ta_tp": 0.0, "n_real": 18, "trans_dt_tp": 0.5, "base_seed": 309000},
        {**c, "name": "Conv_Ta_8", "Ta_tp": 8.0, "T_end_tp": 50.0, "T_stat_start_tp": 24.0, "n_real": 18, "base_seed": 311000},
        # 6. Long-time stationarity T_end = 80 Tp
        {**c, "name": "Conv_Tend_80Tp", "T_end_tp": 80.0, "T_stat_start_tp": 15.0, "n_real": 16, "base_seed": 312000},
        # 7. Unfiltered Obs-S5 crossing check (since production Obs-S5 had k_filter_cut=3.0)
        {**base_2d, "name": "Conv_ObsS5_nofilter", "kind": "obs", "obs_name": "Obs-S5", "models": ["M1", "M3"], "n_real": 18, "base_seed": 315000},
        # 8. Deterministic amplitudes vs Rayleigh Gaussian
        {**c, "name": "Conv_DetAmp_ObsS1", "rayleigh_amp": False, "n_real": 18, "base_seed": 313000},
        # 9. Exact O2 pruning check (98% vs 99.5%)
        {**base_2d, "name": "Conv_O2_keep0p995", "kind": "obs", "obs_name": "Obs-S1", "models": ["M1", "O2"], "o2_keep_frac": 0.995, "n_real": 12, "base_seed": 314000},
    ]

    if mode in ("all", "jonswap"):
        run_suite(suite2, "results_jonswap.json")
    if mode in ("all", "conv"):
        run_suite(suite3, "results_conv.json")


if __name__ == "__main__":
    main()
