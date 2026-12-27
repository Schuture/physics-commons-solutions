#!/usr/bin/env python3
"""Run the offline tests serially, without overwriting any saved outputs."""
from pathlib import Path
from difflib import unified_diff
import os
import sys
import subprocess

root=Path(__file__).resolve().parent
env=os.environ.copy()
for name in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"):
    env[name]="1"
env.update(PYTHONDONTWRITEBYTECODE="1",PYTHONHASHSEED="0")
tests=sorted(root.glob("verify_*.py"))
assert tests
changed=failed=0
for script in tests:
    proc=subprocess.run([sys.executable, "-B", "-W", "error", script.name],
                        cwd=root,env=env,capture_output=True,text=True,check=False)
    if proc.returncode or proc.stderr:
        print(f"{script.name} failed, status {proc.returncode}",flush=True)
        print(proc.stdout,proc.stderr,flush=True)
        failed+=1
        continue
    ref=script.with_suffix(".out")
    expected=ref.read_text()
    if proc.stdout==expected:
        print(f"{script.name} passed, identical output",flush=True)
    else:
        print(f"{script.name} passed, output differs",flush=True)
        print("".join(unified_diff(expected.splitlines(True),proc.stdout.splitlines(True),
                                   fromfile=ref.name,tofile="new run")),flush=True)
        changed+=1
print(f"{len(tests)} scripts, {failed} failures, {changed} differing outputs")
sys.exit(1 if failed else (2 if changed else 0))
