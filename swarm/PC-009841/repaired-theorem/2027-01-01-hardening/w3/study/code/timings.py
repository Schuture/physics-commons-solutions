#!/usr/bin/env python3
"""Summarize the timing-only files from run.sh. They are intentionally unhashed on fresh runs."""
from pathlib import Path
from decimal import Decimal
import argparse
def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('runs',nargs='+',type=Path)
    args=parser.parse_args()
    for run in args.runs:
        total=Decimal(0)
        for g in range(4):
            lines=(run/f'group{g}.log').read_text().splitlines()
            head=lines[0].split()
            if g==0:
                print(' '.join(head[:6]))
            elif head[:6]!=h:
                raise ValueError('mixed runs')
            if head[6:]!=['group',str(g),'stride','1','offset','0']:
                raise ValueError('wrong group or partial')
            h=head[:6]
            label,seconds=lines[-1].split()
            if label!='wall_seconds':
                raise ValueError('missing timer')
            total+=Decimal(seconds)
            print('  group',g,'seconds',seconds)
        print('  total wall seconds for the four sweeps',total)

if __name__=='__main__':
    main()
