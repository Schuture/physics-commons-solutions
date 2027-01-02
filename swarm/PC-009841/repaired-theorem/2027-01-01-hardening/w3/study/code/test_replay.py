#!/usr/bin/env python3
"""Negative control. A strictly negative number can still overstate the
certified margin. Move one recorded endpoint one binary64 step downward.
"""
from pathlib import Path
from tempfile import TemporaryDirectory
import math
import os
import subprocess

from audit import dyadic,require

def previous(token):
    val=float.fromhex(token)
    require(dyadic(token)==val and val<0,'test requires a negative, exact binary64 value')
    mantissa,exponent=math.nextafter(val,-math.inf).hex().split('p')
    new=mantissa.rstrip('0').rstrip('.')+'p'+exponent
    require(dyadic(new)<dyadic(token),'failed to tighten test value')
    return new

def main():
    folder=Path(__file__).resolve().parent/'outputs'
    work=Path('.tmp/w3')
    env=dict(os.environ,OMP_NUM_THREADS='1')
    with TemporaryDirectory(dir=work) as tmp:
        example=Path(tmp)/'single.tsv'
        for prog,base in [('replay',folder),('replay_mpfr',folder/'mpfr')]:
            for g in range(4):
                leaves=(base/f'group{g}.tsv').read_text().splitlines()
                for col in ([11,12] if g==3 else [11]):
                    i=max(range(len(leaves)),key=lambda k:dyadic(leaves[k].split()[col]))
                    row=leaves[i].split()
                    example.write_text(' '.join(row)+'\n')
                    command=[work/prog,str(g),example]
                    ok=subprocess.run(command,env=env,capture_output=True,text=True)
                    require(ok.returncode==0 and 'PASS 1 bounds' in ok.stdout,'unmodified endpoint failed')
                    row[col]=previous(row[col])
                    if g!=3:
                        row[12]=row[11]
                    example.write_text(' '.join(row)+'\n')
                    bad=subprocess.run(command,env=env,capture_output=True,text=True)
                    require(bad.returncode==1 and 'failed claimed upper endpoint' in bad.stderr,
                            (prog,g,i+1,col,bad.stderr))
                    print(f'{prog} group {g} line {i+1} column {col+1} accepted original, rejected one step lower')
    print('PASS')

if __name__=='__main__':
    main()
