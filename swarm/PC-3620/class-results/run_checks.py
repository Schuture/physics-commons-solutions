"""Rerun numerical checks and compare stdout to the included transcripts.

Use from the original project tree so seed_averaging.py can find attempt A's
input files. Exact transcript differences, which may depend on numerical
library versions, are reported independently of the script exit codes.
"""
import argparse
import concurrent.futures
import difflib
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ENV = dict(os.environ, OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
           OMP_NUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1")


def run(script):
    p = subprocess.run([sys.executable, "-B", str(script)], cwd=HERE.parent,
                       env=ENV, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                       text=True, check=False)
    expected = (HERE / "output" / (script.stem + ".txt")).read_text()
    differences = list(difflib.unified_diff(expected.splitlines(keepends=True),
                                            p.stdout.splitlines(keepends=True),
                                            n=1))
    return script.name, p.returncode, p.stderr, differences


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, choices=[1, 2], default=1)
    parser.add_argument("--exact", action="store_true",
                        help="also require the same text as in output/")
    args = parser.parse_args()
    scripts = sorted((HERE / "scripts").glob("*.py"))
    failures, changes, warnings = [], [], []
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.jobs) as pool:
        for name, code, error, diff in pool.map(run, scripts):
            status = "passed" if not code else "FAILED"
            comparison = "different stdout" if diff else "same stdout"
            print(f"{name:<30} {status:<7} {comparison}", flush=True)
            if code:
                failures.append(name)
            if error:
                warnings.append(name)
                print(error)
            if diff:
                changes.append(name)
                print("".join(diff[:24]))
    print(f"{len(scripts)} scripts, {len(failures)} failed, "
          f"{len(warnings)} with stderr, {len(changes)} with changed stdout.")
    return int(bool(failures or (args.exact and changes)))


if __name__ == "__main__":
    sys.exit(main())
