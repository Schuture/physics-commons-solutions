"""Run optional further proofs after polar.py, using no search and no saved tables.

For the main N6 intervals verify.py alone suffices. To include all the
positive extensions and countertests run these two commands in sequence.
    python3 -B -S polar.py --workers 8
    python3 -B -S supplements.py --workers 8
The second command does not need, open or trust any output of the first.
"""
from pathlib import Path
import argparse
import subprocess
import sys
from time import monotonic

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--workers',type=int,default=8,choices=range(1,9))
    args=p.parse_args()
    root=Path(__file__).resolve().parent
    tests=[
        ['relaxed_project.py','--workers',str(args.workers)],
        ['fourier.py'],['five.py'],['five_high.py'],['elementary.py'],
        ['full_tail.py'],['full_cancel.py'],
        ['test_rejection.py'],['test_cancel.py'],
        ['compare.py'],['compare_joint.py']
    ]
    start=monotonic()
    for cmd in tests:
        t=monotonic()
        print('RUN',*cmd,flush=True)
        subprocess.run([sys.executable,'-B','-S','-u',*cmd],cwd=root,check=True)
        print('OK',cmd[0],'seconds',round(monotonic()-t,2),flush=True)
    print('PASS supplementary tests',len(tests),'seconds',round(monotonic()-start,2))
if __name__=='__main__':main()
