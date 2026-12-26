"""Run the independent checks, or just the arithmetic certificates, serially.

Without --refresh the files in diagnostics are left as they are. The numerical
code asserts tolerances. The included text captures one run and may have
different last digits on another machine. Only exact checks require matching
output byte for byte. With --refresh replace the text captures on success.
"""
import argparse
import os
import sys
from pathlib import Path
import subprocess

CERTIFICATES = {"helix_exact", "helix_certificate", "helix_exponential", "pinned_exact"}

def run():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--exact", action="store_true", help="only arithmetic checks")
    p.add_argument("--refresh", action="store_true", help="write new output files next to scripts")
    args=p.parse_args()
    folder=Path(__file__).resolve().parent/"diagnostics"
    scripts=sorted(folder.glob("*.py"))
    if not CERTIFICATES.issubset(s.stem for s in scripts):
        raise RuntimeError("Incomplete certificate directory")
    env=os.environ.copy()
    for v in ("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","BLIS_NUM_THREADS",
              "NUMEXPR_NUM_THREADS","VECLIB_MAXIMUM_THREADS"):
        env[v]="1"
    env.update(PYTHONDONTWRITEBYTECODE="1",PYTHONHASHSEED="0")
    if not __debug__: raise RuntimeError("Assertions must be enabled")
    env.pop("PYTHONOPTIMIZE",None)
    completed=0
    failed=[]
    for s in scripts:
        isexact=s.stem in CERTIFICATES
        if args.exact and not isexact:continue
        capture=s.with_suffix(".txt")
        flags=["-B","-S"] if isexact else ["-B"]
        proc=subprocess.run([sys.executable,*flags,s.name],cwd=folder,env=env,stdout=subprocess.PIPE)
        if proc.returncode:
            print(s.name,"FAILED",proc.returncode,flush=True)
            failed.append(s.name)
            continue
        same=capture.is_file() and proc.stdout==capture.read_bytes()
        if args.refresh: capture.write_bytes(proc.stdout)
        if not args.refresh and isexact and not same:
            print(s.name,"exact output mismatch",flush=True)
            failed.append(s.name)
            continue
        completed+=1
        note="matches output" if same else "output refreshed" if args.refresh else "different numerical text"
        print(s.name,"ok",note,flush=True)
    print("Completed",completed,"failed",len(failed))
    if failed: raise SystemExit("Failures "+", ".join(failed))
if __name__=="__main__":
    run()

