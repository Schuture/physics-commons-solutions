#!/usr/bin/env python3
"""Run short local normalization, coverage and rejection tests.

These diagnostics require the stated Python and python-flint versions.
They are optional. They do not replace the verification commands.
"""
from pathlib import Path
import subprocess
from concurrent.futures import ThreadPoolExecutor
import argparse
import sys

HERE=Path(__file__).resolve().parent
TESTS=('audit_blocks.py','audit_cert.py','audit_cover.py','audit_bounds.py',
       'audit_wick.py','audit_generalized.py','audit_gram.py','alternate/sanity.py',
       'audit_product.py','audit_multiplicity.py','audit_mass.py','audit_windows.py',
       'audit_residues.py','audit_stages.py','projection/challenge.py',
       'stability/weight.py')


def run(path):
    return subprocess.run([sys.executable,path],cwd=HERE,stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT,text=True)


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--workers',type=int,choices=range(1,9),default=4)
    args=ap.parse_args()
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        for path,p in zip(TESTS,pool.map(run,TESTS)):
            print('Run',path,flush=True)
            print(p.stdout,end='',flush=True)
            p.check_returncode()
    print('SHORT AUDITS PASSED',len(TESTS))
