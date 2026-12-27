#!/usr/bin/env python3
"""One-process entry points for the revised calculation (run from any directory).

  python3 run_suite.py check       verify saved results, no ODE integration
  python3 run_suite.py build       build the two numerical targets
  python3 run_suite.py all         fresh serial rerun of the revised results
  python3 run_suite.py all --reuse resume previously completed cases
  python3 run_suite.py bdf         just the independent Python checks

The exploratory screens are separate. See run_fast_remaining.py --help.
"""
import argparse
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS"):
    os.environ[k]="1"
os.environ["PYTHONDONTWRITEBYTECODE"]="1"

def call(*cmd):
    print("+", *cmd, flush=True)
    subprocess.run(cmd, cwd=ROOT, check=True)

def build():
    cxx = os.environ.get("CXX","g++")
    flags = ["-O3", "-ffp-contract=off", "-std=c++17"]
    call(cxx,*flags,"-Wall","-Wextra","cd_sim.cpp","-o","cd_sim")
    call(cxx,*flags,"-shared","-fPIC","review_rhs.cpp","-o","review_rhs.so")

def main():
    parser=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("action", choices=("check","build","all","bdf","bdf-full","tables","core","diagnostics"))
    parser.add_argument("--reuse", action="store_true", help="resume within an unchanged setup")
    args=parser.parse_args()
    action=args.action
    extra=["--reuse"] if args.reuse else []
    py=sys.executable
    if action in ("build","all","core","diagnostics"):
        build()
    if action in ("core","all"):
        call(py,"resolve.py",*extra,"core")
    if action in ("all","diagnostics"):
        call(py,"run_review.py",*extra)
    if action=="all":
        call(py,"resolve.py",*extra,"checks","temperatures","grids","frequency","ablations","binding_scan")
    if action=="bdf":
        call(py,"verify_ref.py")
    if action in ("all","bdf-full"):
        call(py,"verify_ref.py","--full200")
    if action in ("all","tables"):
        call(py,"analyze_results.py","--write")
    if action in ("all","check","tables"):
        call(py,"validate.py")

if __name__=="__main__":
    main()
