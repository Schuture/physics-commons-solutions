"""Resumable resolution & spectral-cutoff convergence driver for PC-001074 revision.

Runs true CRN-paired M1, exact Sharma-Dean O2 (with exact omega = sqrt(g|k|) dispersion),
and West et al. HOS M3 across grid resolutions and spectral cutoffs k_init_cut.
Caches per-realization results in a JSONL directory so ensembles can be cleanly extended.
"""
from __future__ import annotations
import argparse
import json
import math
import os
import pathlib
import sys
import time
from concurrent.futures import ProcessPoolExecutor

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

DIR = pathlib.Path(__file__).parent
sys.path.insert(0, str(DIR))

from spectra import build_nd_wavenumber_spectrum
from run_experiments import _eval_one_realization, summarize_case, OBS_JSON


def print_detailed(s: dict):
    m = s["spectrum_meta"]
    cfg = s["config"]
    kx_max = (cfg["Nx"] / 2.0) / cfg["Lx_lp"]
    ky_max = (cfg["Ny"] / 2.0) / cfg["Ly_lp"]
    print(
        f"\n=== {s['name']} | {cfg['Nx']}x{cfg['Ny']} L={cfg['Lx_lp']}x{cfg['Ly_lp']} "
        f"kc={cfg['k_init_cut']} (kmax={kx_max:.2f},{ky_max:.2f}) dt=Tp/{cfg['dt_div']} "
        f"| n={s['n_real_stable']}/{s['n_real_total']} ({s['wall_seconds']}s) | "
        f"E_ret={m['energy_retained_frac']:.4f} eps={m['eps_kpHs2']:.4f} R_fed={m['R_fedele']:.2f} ==="
    )
    for mod in cfg["models"]:
        if mod not in s["models"]:
            continue
        md = s["models"][mod]
        sh = md["spatial_H_exc"]
        sc = md["spatial_C_exc"]
        print(
            f"  {mod:3s}: l3={md['lam3'][0]:+.4f} l40={md['lam40'][0]:+.4f}[{md['lam40'][1]:+.4f},{md['lam40'][2]:+.4f}] | "
            f"P1.4={sh['1.40']['P']:.4e} P1.6={sh['1.60']['P']:.4e} P1.8={sh['1.80']['P']:.4e} "
            f"P2.0={sh['2.00']['P']:.3e}({sh['2.00']['count']}/{sh['2.00']['total']}) "
            f"C1.25={sc['1.25']['P']:.3e} dH={md['dH_rel_max']:.1e} slp={md['max_slope_max']:.2f}"
        )
    for dk in ("M3_minus_M1", "M3_minus_O2", "O2_minus_M1"):
        if dk not in s["diffs"]:
            continue
        dv = s["diffs"][dk]
        rh = dv.get("ratios_spatial_H", {})
        r14 = f"{rh['1.40']:.4f}" if rh.get("1.40") is not None else "n/a"
        r16 = f"{rh['1.60']:.4f}" if rh.get("1.60") is not None else "n/a"
        r18 = f"{rh['1.80']:.4f}" if rh.get("1.80") is not None else "n/a"
        r20 = f"{rh['2.00']:.4f}" if rh.get("2.00") is not None else "n/a"
        rc = f"{dv['ratio_spatial_P_Cgt1p25']:.3f}" if dv.get("ratio_spatial_P_Cgt1p25") is not None else "n/a"
        print(
            f"  DIFF {dk:11s}: dl40={dv['d_lam40'][0]:+.4f}[{dv['d_lam40'][1]:+.4f},{dv['d_lam40'][2]:+.4f}] | "
            f"ratios H>(1.4/1.6/1.8/2.0)=({r14}/{r16}/{r18}/{r20}) | C>1.25={rc}"
        )
    if "M1" in s["models"] and "M3" in s["models"]:
        b1 = s["models"]["M1"].get("buoy_H_exc", {})
        b3 = s["models"]["M3"].get("buoy_H_exc", {})
        if b1 and b3 and b1["1.40"]["P"] > 0:
            br14 = b3["1.40"]["P"] / b1["1.40"]["P"]
            br16 = b3["1.60"]["P"] / b1["1.60"]["P"] if b1["1.60"]["P"] > 0 else float("nan")
            br20 = b3["2.00"]["P"] / b1["2.00"]["P"] if b1["2.00"]["P"] > 0 else float("nan")
            print(
                f"  BUOY M3/M1: H>1.4={br14:.4f} H>1.6={br16:.4f} H>2.0={br20:.4f} "
                f"(M1={b1['2.00']['count']}/{b1['2.00']['total']} M3={b3['2.00']['count']}/{b3['2.00']['total']})"
            )


def run_resumable_case(cfg: dict, workers: int, cache_dir: pathlib.Path) -> dict:
    t0 = time.perf_counter()
    cache_dir.mkdir(parents=True, exist_ok=True)
    cfile = cache_dir / f"{cfg['name']}.jsonl"

    if cfg["kind"] == "obs":
        sp = build_nd_wavenumber_spectrum(
            "obs", cfg["Lx_lp"], cfg["Ly_lp"], cfg["Nx"], cfg["Ny"],
            k_init_cut=cfg["k_init_cut"], obs_json=OBS_JSON, obs_name=cfg["obs_name"],
            use_avg2p5h=cfg.get("use_avg2p5h", False),
            collapse_1d=cfg.get("collapse_1d", False),
            spread_scale=cfg.get("spread_scale", 1.0),
            target_eps_override=cfg.get("target_eps_override", None),
        )
    else:
        sp = build_nd_wavenumber_spectrum(
            "jonswap", cfg["Lx_lp"], cfg["Ly_lp"], cfg["Nx"], cfg["Ny"],
            k_init_cut=cfg["k_init_cut"], gamma=cfg.get("gamma", 3.3),
            eps_target=cfg.get("eps_target", 0.12),
            cos_power=cfg.get("cos_power", 24.0),
            collapse_1d=cfg.get("collapse_1d", False),
        )

    # Load existing cached realizations
    cached: dict[int, dict] = {}
    if cfile.exists():
        for line in cfile.read_text().splitlines():
            if line.strip():
                rec = json.loads(line)
                cached[int(rec["real_idx"])] = rec

    n_req = cfg["n_real"]
    base_seed = cfg.get("base_seed", 400000)
    missing = [i for i in range(n_req) if i not in cached]

    if missing:
        tasks = [(cfg, i, base_seed + i, sp["S"], sp["Lx"], sp["Ly"]) for i in missing]
        if workers <= 1:
            new_res = []
            for tk in tasks:
                r = _eval_one_realization(tk)
                new_res.append(r)
                with cfile.open("a") as fh:
                    fh.write(json.dumps(r) + "\n")
        else:
            new_res = []
            with ProcessPoolExecutor(max_workers=workers) as ex:
                for r in ex.map(_eval_one_realization, tasks):
                    new_res.append(r)
                    with cfile.open("a") as fh:
                        fh.write(json.dumps(r) + "\n")
        for r in new_res:
            cached[int(r["real_idx"])] = r

    results = [cached[i] for i in range(n_req)]
    wall_s = time.perf_counter() - t0
    out = summarize_case(cfg, sp["meta"], results, wall_s)
    print_detailed(out)
    return out


def get_cases(preset: str, n_override: int | None = None) -> list[dict]:
    def nr(n):
        return n if n_override is None else n_override

    base = dict(
        kind="obs", obs_name="Obs-S1",
        Lx_lp=24, Ly_lp=24, dt_div=20, Ta_tp=4.0, T_end_tp=45.0, T_stat_start_tp=15.0,
        snap_dt_tp=2.5, trans_dt_tp=1.0, row_step=1,
        models=["M1", "O2", "M3"], o2_keep_frac=0.98, o2_batch=True, o2_trans_full=False,
    )

    if preset == "scout_s1":
        return [
            {**base, "name": "Rev_ObsS1_128x64_kc2p5", "Nx": 128, "Ny": 64, "k_init_cut": 2.5, "n_real": nr(6), "base_seed": 410000},
            {**base, "name": "Rev_ObsS1_160x80_kc3p0", "Nx": 160, "Ny": 80, "k_init_cut": 3.0, "n_real": nr(6), "base_seed": 420000},
            {**base, "name": "Rev_ObsS1_192x96_kc3p0", "Nx": 192, "Ny": 96, "k_init_cut": 3.0, "n_real": nr(6), "base_seed": 430000},
            {**base, "name": "Rev_ObsS1_256x128_kc3p0", "Nx": 256, "Ny": 128, "k_init_cut": 3.0, "n_real": nr(6), "base_seed": 440000},
            {**base, "name": "Rev_ObsS1_256x128_kc2p5", "Nx": 256, "Ny": 128, "k_init_cut": 2.5, "n_real": nr(6), "base_seed": 450000},
            {**base, "name": "Rev_ObsS1_256x128_kc3p5", "Nx": 256, "Ny": 128, "k_init_cut": 3.5, "n_real": nr(6), "base_seed": 460000},
        ]

    if preset == "scout_s1_extra":
        return [
            {**base, "name": "Rev_ObsS1_192x96_kc2p5", "Nx": 192, "Ny": 96, "k_init_cut": 2.5, "n_real": nr(6), "base_seed": 470000},
            {**base, "name": "Rev_ObsS1_320x160_kc3p0", "Nx": 320, "Ny": 160, "k_init_cut": 3.0, "n_real": nr(2), "base_seed": 480000},
        ]

    if preset == "prod_s1":
        return [
            {**base, "name": "Rev_ObsS1_128x64_kc2p5", "Nx": 128, "Ny": 64, "k_init_cut": 2.5, "n_real": nr(12), "base_seed": 410000},
            {**base, "name": "Rev_ObsS1_160x80_kc3p0", "Nx": 160, "Ny": 80, "k_init_cut": 3.0, "n_real": nr(20), "base_seed": 420000},
            {**base, "name": "Rev_ObsS1_192x96_kc3p0", "Nx": 192, "Ny": 96, "k_init_cut": 3.0, "n_real": nr(20), "base_seed": 430000},
            {**base, "name": "Rev_ObsS1_256x128_kc3p0", "Nx": 256, "Ny": 128, "k_init_cut": 3.0, "n_real": nr(14), "base_seed": 440000},
        ]

    if preset == "obs_other_192":
        return [
            {**base, "name": "Rev_ObsS2_192x96_kc3p0", "obs_name": "Obs-S2", "Nx": 192, "Ny": 96, "k_init_cut": 3.0, "n_real": nr(12), "base_seed": 520000},
            {**base, "name": "Rev_ObsS3_192x96_kc3p0", "obs_name": "Obs-S3", "Nx": 192, "Ny": 96, "k_init_cut": 3.0, "n_real": nr(10), "base_seed": 530000},
            {**base, "name": "Rev_ObsS4_192x96_kc3p0", "obs_name": "Obs-S4", "Nx": 192, "Ny": 96, "k_init_cut": 3.0, "n_real": nr(10), "base_seed": 540000},
            {**base, "name": "Rev_ObsS5_192x96_kc3p0", "obs_name": "Obs-S5", "Nx": 192, "Ny": 96, "k_init_cut": 3.0, "n_real": nr(10), "base_seed": 550000},
            {**base, "name": "Rev_ObsS6_192x96_kc3p0", "obs_name": "Obs-S6", "Nx": 192, "Ny": 96, "k_init_cut": 3.0, "n_real": nr(10), "base_seed": 560000},
        ]

    if preset == "obs_other_256":
        return [
            {**base, "name": "Rev_ObsS2_256x128_kc3p0", "obs_name": "Obs-S2", "Nx": 256, "Ny": 128, "k_init_cut": 3.0, "n_real": nr(12), "base_seed": 620000},
            {**base, "name": "Rev_ObsS3_256x128_kc3p0", "obs_name": "Obs-S3", "Nx": 256, "Ny": 128, "k_init_cut": 3.0, "n_real": nr(8), "base_seed": 630000},
            {**base, "name": "Rev_ObsS4_256x128_kc3p0", "obs_name": "Obs-S4", "Nx": 256, "Ny": 128, "k_init_cut": 3.0, "n_real": nr(8), "base_seed": 640000},
            {**base, "name": "Rev_ObsS5_256x128_kc3p0", "obs_name": "Obs-S5", "Nx": 256, "Ny": 128, "k_init_cut": 3.0, "n_real": nr(8), "base_seed": 650000},
            {**base, "name": "Rev_ObsS6_256x128_kc3p0", "obs_name": "Obs-S6", "Nx": 256, "Ny": 128, "k_init_cut": 3.0, "n_real": nr(8), "base_seed": 660000},
        ]

    if preset == "final_verify":
        return [
            {**base, "name": "Rev_ObsS1_320x160_kc3p0", "Nx": 320, "Ny": 160, "k_init_cut": 3.0, "n_real": nr(4), "base_seed": 480000},
            {**base, "name": "Rev_ObsS2_256x128_kc3p0", "obs_name": "Obs-S2", "Nx": 256, "Ny": 128, "k_init_cut": 3.0, "n_real": nr(4), "base_seed": 620000},
            {**base, "name": "Rev_ObsS1_256x128_kc3p0_dt32", "Nx": 256, "Ny": 128, "k_init_cut": 3.0, "dt_div": 32, "n_real": nr(2), "base_seed": 440000},
        ]

    if preset == "verify_checks":
        return [
            {**base, "name": "Rev_ObsS1_256x128_kc3p0_dt32", "Nx": 256, "Ny": 128, "k_init_cut": 3.0, "dt_div": 32, "n_real": nr(4), "base_seed": 440000},
            {**base, "name": "Rev_ObsS1_256x256_kc3p0", "Nx": 256, "Ny": 256, "k_init_cut": 3.0, "n_real": nr(4), "base_seed": 490000},
        ]

    raise ValueError(f"Unknown preset: {preset}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--preset", required=True)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--n-real", type=int, default=None)
    ap.add_argument("--cache-dir", default=".tmp/rev_cache")
    ap.add_argument("--out", default="submission/results_conv_revised.json")
    args = ap.parse_args()

    cache_dir = pathlib.Path(args.cache_dir)
    out_path = pathlib.Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    # Load existing output JSON and merge by case name
    if out_path.exists():
        all_out = json.loads(out_path.read_text())
    else:
        all_out = {"suite": "resolution_convergence_revision", "workers": args.workers, "cases": []}
    by_name = {c["name"]: c for c in all_out["cases"]}

    cases = get_cases(args.preset, n_override=args.n_real)
    for cfg in cases:
        res = run_resumable_case(cfg, args.workers, cache_dir)
        by_name[cfg["name"]] = res
        all_out["cases"] = list(by_name.values())
        out_path.write_text(json.dumps(all_out, indent=1))
    print(f"\nSaved {len(all_out['cases'])} cases to {out_path}")


if __name__ == "__main__":
    main()
