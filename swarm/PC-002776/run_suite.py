"""Orchestrator for PC-002776 3D pseudospectral MHD production + convergence suite.
Skips any run whose data/<name>_summary.json already exists.
Usage:
  python3 -u run_suite.py --stage 1 --threads 5
  python3 -u run_suite.py --stage 2 --threads 5
"""
import argparse
import os
import time
from run_recomb_mhd import run_cosmo_sim
from run_tva_benchmark import run_tva

MAIN = dict(N=128, L_kpc=32.0, B0_nG=0.04, kp=8.0, alpha_spec=4.0, spec_type="gauss",
            seed=42, nu=2.0e-3, eta=2.0e-3, z_start=3000.0, z_end=100.0,
            cfl=0.30, dtau_max=0.015, couple_heating=True)


def get_stage_runs(stage):
    runs = []
    if stage == 1:
        # 1. Primary helicity sweep (matched seed, nu, kp)
        for h in [0.0, 0.25, 0.50, 0.75, 1.0]:
            runs.append((f"main_h{int(round(h*100)):03d}", "cosmo", {**MAIN, "helicity_frac": h}))
        # 2. Sample variance (3 seeds for h=0, 1)
        for sd in [101, 202]:
            for h in [0.0, 1.0]:
                runs.append((f"seed{sd}_h{int(round(h*100)):03d}", "cosmo", {**MAIN, "helicity_frac": h, "seed": sd}))
        # 3. Grid convergence lower tier
        for h in [0.0, 1.0]:
            runs.append((f"conv_N64_h{int(round(h*100)):03d}", "cosmo", {**MAIN, "N": 64, "helicity_frac": h}))
        # 4. Initial spectrum robustness (Saffman k^2 & power-law UV Batchelor)
        for h in [0.0, 1.0]:
            runs.append((f"saff_h{int(round(h*100)):03d}", "cosmo", {**MAIN, "alpha_spec": 2.0, "helicity_frac": h}))
        for h in [0.0, 1.0]:
            runs.append((f"batch_h{int(round(h*100)):03d}", "cosmo", {**MAIN, "spec_type": "batchelor", "helicity_frac": h}))
        # 5. Heating-ionization feedback toggle
        for h in [0.0, 1.0]:
            runs.append((f"nocpl_h{int(round(h*100)):03d}", "cosmo", {**MAIN, "couple_heating": False, "helicity_frac": h}))
        # 6. Dissipation (Re / Lu) sweep
        for nu, tag in [(4.0e-3, "nu4e3"), (1.0e-3, "nu1e3")]:
            for h in [0.0, 1.0]:
                runs.append((f"{tag}_h{int(round(h*100)):03d}", "cosmo", {**MAIN, "nu": nu, "eta": nu, "helicity_frac": h}))
        # 7. Stronger drag regime (L=16 kpc, B0=0.04 nG -> ~2x higher b_rms0 & drag loss)
        for h in [0.0, 1.0]:
            runs.append((f"sdrag_h{int(round(h*100)):03d}", "cosmo",
                         {**MAIN, "L_kpc": 16.0, "B0_nG": 0.04, "kp": 10.0, "nu": 1.0e-3, "eta": 1.0e-3, "helicity_frac": h}))
        # 8. Numerical convergence: CFL halving, z_start=4500, box size (matched physical ell_B = 4 kpc)
        for h in [0.0, 1.0]:
            runs.append((f"cfl_h{int(round(h*100)):03d}", "cosmo", {**MAIN, "cfl": 0.15, "dtau_max": 0.0075, "helicity_frac": h}))
        for h in [0.0, 1.0]:
            runs.append((f"z4500_h{int(round(h*100)):03d}", "cosmo", {**MAIN, "z_start": 4500.0, "helicity_frac": h}))
        for h in [0.0, 1.0]:
            runs.append((f"box12_h{int(round(h*100)):03d}", "cosmo", {**MAIN, "L_kpc": 48.0, "kp": 12.0, "helicity_frac": h}))
    elif stage == 2:
        # High-res grid convergence (192^3 & 256^3 at fixed nu=eta=2e-3) + dedicated 3D FSR TVA test
        for h in [0.0, 1.0]:
            runs.append((f"conv_N192_h{int(round(h*100)):03d}", "cosmo", {**MAIN, "N": 192, "helicity_frac": h}))
        for h in [0.0, 1.0]:
            runs.append((f"box12m_h{int(round(h*100)):03d}", "cosmo",
                         {**MAIN, "L_kpc": 48.0, "kp": 12.0, "nu": 2.0e-3/2.25, "eta": 2.0e-3/2.25, "helicity_frac": h}))
        for h in [0.0, 1.0]:
            runs.append((f"tva2_h{int(round(h*100)):03d}", "tva",
                         dict(N=128, kp=10.0, b_rms0=2.0, gamma=60.0, nu=5.0e-5, eta=5.0e-5, t_end=6.0, h=h, seed=42)))
    elif stage == 3:
        # Revision diffusivity-convergence & low-pre-recombination-loss checks:
        # 1. Ordinary Laplacian nu=eta=5e-4 at N=192^3 (extends 4x -> 8x Laplacian sweep)
        for h in [0.0, 1.0]:
            runs.append((f"nu5e4_N192_h{int(round(h*100)):03d}", "cosmo",
                         {**MAIN, "N": 192, "nu": 5.0e-4, "eta": 5.0e-4, "helicity_frac": h}))
        # 2. 6th-order hyperdiffusion (k^6, Pm=1) eliminating z>=1500 Ohmic loss (2-point check)
        for h in [0.0, 1.0]:
            runs.append((f"hyp3_res_h{int(round(h*100)):03d}", "cosmo",
                         {**MAIN, "N": 128, "nu": 1.0e-8, "eta": 1.0e-8, "hyper_order": 3, "helicity_frac": h}))
        for h in [0.0, 1.0]:
            runs.append((f"hyp3_h{int(round(h*100)):03d}", "cosmo",
                         {**MAIN, "N": 128, "nu": 2.0e-9, "eta": 2.0e-9, "hyper_order": 3, "helicity_frac": h}))
    return runs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", type=int, default=1)
    ap.add_argument("--threads", type=int, default=5)
    ap.add_argument("--out_dir", type=str, default="data")
    ap.add_argument("--only", type=str, default=None, help="comma-separated subset of run names")
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)
    runs = get_stage_runs(args.stage)
    if args.only:
        keep = set(args.only.split(","))
        runs = [r for r in runs if r[0] in keep]
    t0 = time.perf_counter()
    for name, kind, kw in runs:
        pfx = os.path.join(args.out_dir, name)
        if os.path.exists(pfx + "_summary.json"):
            print(f"[SKIP existing] {name}")
            continue
        print(f"\n>>> Running {name} ({kind}) ...")
        if kind == "cosmo":
            run_cosmo_sim(nthreads=args.threads, measure=(kw["N"] >= 128), out_prefix=pfx, **kw)
        else:
            run_tva(nthreads=args.threads, out_prefix=pfx, **kw)
    print(f"\n=== Stage {args.stage} finished in {(time.perf_counter()-t0)/60:.2f} min ===")


if __name__ == "__main__":
    main()
