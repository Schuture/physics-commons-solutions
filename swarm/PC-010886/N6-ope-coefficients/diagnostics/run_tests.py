"""Run the additional diagnostic scripts, separate from verification of the claims.

Each test runs in a new interpreter with no imported tables. The order-47
extra comparisons in NOTES.md with additional arguments are optional.
"""
from pathlib import Path
import sys,subprocess,time
from concurrent.futures import ThreadPoolExecutor,as_completed

ROOT=Path(__file__).resolve().parents[1]
# These are the standard diagnostic entry points at the time of the run.
NAMES=(
    'long_mixed long_equal angfast full_tail fourier poles elementary '
    'even_jets cancel focus oddscalar full_cancel five all_odd margins '
    'level2 mft levels pde rejection joint share stress affine blocks '
    'boxes compact envelope focus47 intervals legs mutations polar '
    'separable window'
).split()

def one(name):
    path=ROOT/('test_'+name+'.py')
    args=['--workers','3'] if name=='long_mixed' else []
    t=time.monotonic()
    result=subprocess.run([sys.executable,'-B','-S','-u',path.name,*args],cwd=ROOT,
                          stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
    print(path.name,'OK' if result.returncode==0 else 'FAIL','seconds',
          round(time.monotonic()-t,2),flush=True)
    return result

def main():
    t=time.monotonic()
    if len(set(NAMES))!=len(NAMES):raise ValueError('duplicate test')
    # At most one three-worker test and five single-process tests at a time.
    with ThreadPoolExecutor(6) as group:
        tasks={group.submit(one,k):k for k in NAMES}
        results={tasks[q]:q.result() for q in as_completed(tasks)}
    for k in NAMES:
        print('---',k)
        print(results[k].stdout,end='')
        results[k].check_returncode()
    print('PASS',len(NAMES),'diagnostic programs in',round(time.monotonic()-t,2),'seconds')

if __name__=='__main__':main()
