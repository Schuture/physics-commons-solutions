#!/usr/bin/env python3
"""Check the archive and repeat all 30 small KA runs with a fresh build.

From the submission directory use python3 audit/replay_ka.py. Add --inventory
to skip compilation, or --prepare to start with the cooling protocol instead.
Default replay uses the archived coordinates. Comparison is at the byte level
on the reference toolchain. Differences on another machine can include
eigenvector signs or floating-point rounding.
"""
import argparse
from pathlib import Path
import subprocess
import sys
import tempfile
import difflib

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from build_tables import NAMES, jobs, snapshots


def main():
    p = argparse.ArgumentParser(description=__doc__)
    switch=p.add_mutually_exclusive_group()
    switch.add_argument('--inventory',action='store_true')
    switch.add_argument('--prepare',action='store_true')
    args=p.parse_args()
    expected={i:(s,n) for s,n,i in jobs()}
    allids=set()
    for i,b in snapshots(ROOT/'data'/'minima.txt.gz'):
        assert i in expected and i not in allids
        s,n=expected[i]
        lines=b.splitlines()
        count,exp,rho,*stats=lines[0].split()
        assert int(count)==n and len(lines)==n+1 and float(rho)==float(s['rho'])
        assert int(exp)==(0 if s['model']=='KALJ' else int(s['model'][3:]))
        assert len(stats)==4 and all(len(r.split())==3 for r in lines[1:])
        allids.add(i)
    assert allids==set(expected)
    print(len(allids),'minimum records match the manifest.',flush=True)
    if args.inventory:
        return
    ids=[i for i,(s,n) in expected.items() if s['model']=='KALJ' and n==1024]
    with tempfile.TemporaryDirectory(dir=Path.cwd()) as temp:
        dest=Path(temp)
        cmd=['bash',str(ROOT/'run_batch1.sh'),'--dest',str(dest)]
        if not args.prepare:
            cmd.append('--from-minima')
        for i in ids:
            cmd.extend(['--seed',str(i)])
        subprocess.run(cmd,check=True)
        for name in NAMES:
            with (ROOT/'data'/(name+'.tsv')).open('rb') as f:
                ref=[next(f)]+[x for x in f if int(x.split(b'\t',1)[0]) in ids]
            new=(dest/'data'/(name+'.tsv')).read_bytes().splitlines(keepends=True)
            if ref!=new:
                diff=difflib.diff_bytes(difflib.unified_diff,ref,new,n=0)
                for j,line in enumerate(diff):
                    if j>=6:
                        break
                    print(line.decode().rstrip())
                raise ValueError(f"{name} is not byte-identical, check the build and numerical tolerances")
            print(name,len(ref)-1,'rows reproduced')
    print('All five TSVs match for',len(ids),'small KA boxes.')


if __name__=='__main__':
    main()
