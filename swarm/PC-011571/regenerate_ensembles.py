#!/usr/bin/env python3
"""Optional one-core reconstruction of the earlier multi-sample design.

This is much more expensive than reproducing the revision from its saved data.
No configurations from this separate job are added to the reported samples.
"""
import os
for name in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS"):
    os.environ[name] = "1"
import argparse
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent

# N, Tp, target sweeps, number of initial seeds, batch seed base, shear subset, PHM subset.
DESIGN = [
    (500, "0.50", 1000,160,100000, 0, 0),
    (500, "0.14", 3500,160,110000, 0, 0),
    (500, "0.08", 6000,120,120000, 0, 0),
    (1000,"0.50", 1000,160,200000,80,16),
    (1000,"0.14", 3500,160,210000,80,16),
    (1000,"0.08", 6000,120,220000, 0,12),
    (4000,"0.50",  900, 80,300000,32, 8),
    (4000,"0.14", 3000, 64,310000,12, 8),
    (4000,"0.08", 5500, 40,320000, 0, 6)
]


def run(*args):
    subprocess.run([str(arg) for arg in args], check=True)


def generate(target, smoke=False, wave_packets=False):
    binary = target/"glass2d"
    configs, npz, figs = target/"minima", target/"npz", target/"figures"
    for p in (configs,npz,figs,target/"excluded"):
        p.mkdir(parents=True, exist_ok=True)
    run("g++","-O3","-march=native","-std=c++17","-fopenmp","-Wall","-Wextra",
        "-o",binary,ROOT/"glass2d.cpp")
    import analyze2d
    from run_analysis import run_ensemble
    design = [(500,"0.50",1000,2,100000,0,0)] if smoke else DESIGN
    for n,tp,sweeps,count,base,eh,phm in design:
        tag = f"N{n}_Tp{tp}"
        tag_eh = f"N{n}EH_Tp{tp}"
        run(binary,"batch",n,1.,tp,sweeps,count,base,"1e-12",0,configs/tag,
            min(n,1000),8 if wave_packets and n==4000 else 0)
        for idx in range(count):
            saved = configs/f"{tag}_s{idx:04d}.bin"
            if tag=="N1000_Tp0.50" and idx in (62,86):
                # Preserve the original roster, even on a compiler where the quench succeeds.
                saved.rename(target/"excluded"/saved.name)
                continue
            st = analyze2d.load_state(saved)
            if not (st["Nb"] > 0 and 0. <= st["frms"] < 1.e-9):
                raise ValueError(f"Inspect quench {saved.name} before comparing rosters")
            if idx < eh:
                relaxed = configs/f"{tag_eh}_s{idx:04d}.bin"
                run(binary,"remin",saved,"1e-12",1,relaxed)
                if not (0. <= analyze2d.load_state(relaxed)["frms"] < 1.e-9):
                    raise ValueError(f"Inspect quench {relaxed.name} before comparing rosters")
        for label,seeds in [(tag,phm)] + ([(tag_eh,0)] if eh else []):
            run_ensemble(str(configs/f"{label}_s*.bin"),str(npz/(label+".npz")),
                         n_modes={500:80,1000:120,4000:160}[n], n_bond=30,
                         do_phm_count=seeds, phm_stride=12.0 if n==4000 else 7.5,
                         pw_nmax=6, workers=1)
    summary = target/"summary_results.json"
    run(sys.executable,ROOT/"fit_and_plot.py",npz,summary,figs)
    run(sys.executable,ROOT/"extra_checks.py",npz,summary)
    run(sys.executable,ROOT/"make_figures.py",npz,configs,summary,figs)
    print("Recalculated ensemble output:", summary)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path, help="New working directory for the separate run")
    job = parser.add_mutually_exclusive_group(required=True)
    job.add_argument("--smoke", action="store_true", help="Two 500-particle fixed-box samples only")
    job.add_argument("--full", action="store_true", help="All multi-sample ensembles (expensive)")
    parser.add_argument("--wave-packets", action="store_true", help="Optional propagation for the first eight 4k states per Tp")
    args = parser.parse_args()
    if args.out.exists() and any(args.out.iterdir()):
        parser.error("Use a fresh output folder to keep sample rosters separate")
    generate(args.out.resolve(), smoke=args.smoke, wave_packets=args.wave_packets)

