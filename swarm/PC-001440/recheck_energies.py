"""Re-evaluate stored structures with ordinary LAMMPS run 0 and the pinned files.

No optimizer, no forces imported from the searches, default 2 Å skin. The
selected Fe/H coordinates and the clean Fe references are the only inputs
other than the force fields. One LAMMPS instance per model.
"""
from __future__ import annotations

import argparse
import csv
from pathlib import Path
import numpy as np

from prepare_cells import POTS, DATA, cellfile
from validate_stgb import POTENTIALS
from download_potentials import FILES, sha256_file


def single_points(pot):
    from lammps import lammps
    style,path = POTENTIALS[pot]
    expected=next(d for rel,url,d in FILES if path.endswith(rel))
    assert sha256_file(Path(path))==expected
    l=lammps(cmdargs=['-screen','none','-log','none'])
    l.commands_list(['units metal','atom_style atomic','boundary p p f',
                     'region big block 0 100 0 100 0 100 units box','create_box 2 big',
                     'mass 1 55.845','mass 2 1.008',f'pair_style {style}',
                     f'pair_coeff * * "{path}" Fe H','thermo_style custom step pe fmax',
                     'neighbor 2.0 bin','neigh_modify delay 0 every 1 check yes'])
    def evaluate(box,x,nfe):
        xyz=x.copy()
        xyz[:,:2]%=box[:2]
        types = [1]*nfe+[2]*(len(x)-nfe)
        l.command('delete_atoms group all')
        l.command(f'change_box all x final 0 {box[0]:.15g} y final 0 {box[1]:.15g} '
                  f'z final 0 {box[2]:.15g} units box')
        l.create_atoms(len(x),list(range(1,len(x)+1)),types,xyz.ravel().tolist())
        l.command('run 0 post no')
        assert l.get_natoms()==len(x)
        force=float(np.max(np.abs(l.numpy.extract_atom('f')[:len(x)])))
        return float(l.get_thermo('pe')),force
    return l,evaluate


def check(key,kind,b,x,nfe,e,fun):
    pe,f=fun(b,x,nfe)
    assert abs(pe-e)<1e-6, (key,pe-e)
    if kind=='selected':
        assert f<1.01e-4,(key,f)
    return dict(key=key,kind=kind,n_fe=nfe,n_h=len(x)-nfe,E_stored_eV=e,E_run0_eV=pe,
                difference_eV=pe-e,max_component_eVA=f)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--pots',nargs='+',default=POTS)
    parser.add_argument('--labels',nargs='+')
    parser.add_argument('--save',action='store_true',help='save the full check to data/single_points.csv')
    args=parser.parse_args()
    rows=[]
    for pot in args.pots:
        l,fun=single_points(pot)
        treated=set()
        try:
            for p in sorted((DATA/'refined').glob(f'*_{pot}_*.npz')):
                if '.' in p.stem:
                    continue
                label,_,suffix=p.stem.split('_')
                if args.labels and label not in args.labels:
                    continue
                role=suffix[0]
                with np.load(cellfile(label,pot)) as c:
                    b,fe,e0=c['box'],c[role],float(c['e'+role])
                name=f'{label}_{pot}_{role}0'
                if name not in treated:
                    rows.append(check(name,'clean',b,fe,len(fe),e0,fun))
                    treated.add(name)
                with np.load(p) as a:
                    i=int(a['pick'])
                    rows.append(check(p.stem,'selected',b,a['final'][i],len(fe),float(a['energy'][i]),fun))
        finally:
            l.close()
    for kind in ['clean','selected']:
        a=[r for r in rows if r['kind']==kind]
        print(kind,len(a),'largest energy difference (eV)',max(abs(r['difference_eV']) for r in a),
              'largest |force component| (eV/A)',max(r['max_component_eVA'] for r in a))
    if args.save:
        assert not args.labels and set(args.pots)==set(POTS)
        from run_plan import records
        planned={r['key'] for r in records()}
        assert planned=={r['key'] for r in rows if r['kind']=='selected'}
        assert len(rows)==128+len(planned)
        with (DATA/'single_points.csv').open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
            w.writeheader()
            w.writerows(rows)


if __name__=='__main__':
    main()
