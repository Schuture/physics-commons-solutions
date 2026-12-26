#!/usr/bin/env python3
"""Reproduce the referee's change of just --n_c on the submitted grid.
For diagnosis only. The legacy p and k grids have coincident nodes.
"""
from pathlib import Path
import argparse
import subprocess

FIXED = """--model rpa --ref g0 --ell 0 --rs 0.25 --T 0.01
--k_compact 1 --n_kseg 3 --n_wlin 4 --n_wlog 8 --w_cut_lin 0.15
--w_max 30 --n_c1 24 --n_lseg 4 --n_pseg 3 --n_m 3 --m_grow 5.5
--n_m0 1 --wm_max 60 --do_fine1 0""".split()

COLUMNS = 'nc rs T lam0 dlam_tri dlam_cr dlam_sig2 dlam_tot lam_vc_full RV'.split()

def parse(text):
    header, row = text.strip().splitlines()
    labels = header.lstrip('# ').split()
    data = row.split()
    assert len(data) == len(labels)
    return dict(zip(labels,data))

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--exe', type=Path, default=Path('plasmon_vc_v3'))
    parser.add_argument('--logs',type=Path,nargs=2,help='reprocess two saved driver logs')
    args = parser.parse_args()
    with open('legacy_test.dat','w') as out:
        print('#',' '.join(COLUMNS),file=out)
        for j,n in enumerate([4,12]):
            if args.logs:
                text=args.logs[j].read_text()
            else:
                text=subprocess.check_output([str(args.exe.resolve()),*FIXED,'--n_c',str(n)],
                                             text=True)
            row=parse(text)
            assert int(row['nc'])==n and int(row['nk'])==12 and int(row['nw'])==12
            assert int(row['np'])==12 and int(row['nm'])==44
            print(n,*(f'{float(row[c]):.5f}' for c in COLUMNS[1:]),file=out)
    print(Path('legacy_test.dat').read_text(),end='')
if __name__=='__main__':
    main()
