"""Optional reruns of the pre-existing probe sample and clean large-cell checks.

Only the small clean cells and the two H-bearing large geometries are needed
by the revised H searches. The other large *clean* results are retained as
posted measurements. Use large to rebuild those from the same shifts.
"""
import argparse
import csv
import time
import numpy as np
from prepare_cells import DATA, POTS, STUDY_GBS, cellfile, bicrystal, BULK
from validate_stgb import (find_h_voids_in_gb, EV_A2_TO_JM2 as C, relax_atoms, make_lmp)


def probe(i):
    with np.load(cellfile('G'+str(i),'pace')) as c:
        box,fe,z,e0=c['box'],c['G'],float(c['z']),float(c['eG'])
    ty=np.r_[np.ones(len(fe),dtype=int),2]
    v=find_h_voids_in_gb(fe,box,z,n_sites=8 if i==6 else 12,half_w=2.,merge_d=1.4 if i==6 else .95)
    out=[]
    for j,h in enumerate(v):
        traps=[]
        for pot in POTS[:2]:
            e,_,_,_=relax_atoms(pot,box,np.vstack([fe,h]),ty,pbc='p p f',
                                ftol=1e-4 if i==6 else 1e-5,maxiter=200 if i==6 else 250)
            traps.append(BULK[pot]['E_ins_T_eV']-(e-e0))
        row=dict(gb=STUDY_GBS[i]['name'],site_idx=j,x=round(float(h[0]),3),y=round(float(h[1]),3),
                 z_rel_gb=round(float(h[2]-z),3),E_trap_pace_eV=round(traps[0],4),
                 E_trap_nqc_eV=round(traps[1],4),dEQ_GB_eV=round(traps[1]-traps[0],4))
        out.append(row)
    return out


def large(i,pot):
    data=bicrystal(i,'pace' if pot=='nqc' else pot,large=True)
    area=np.prod(data['box'][:2])
    w=(data['eL']+data['eU']-data['eG'])*C/area
    lmp=make_lmp(pot,data['box'],data['G'],np.ones(len(data['G']),int),pbc='p p f')
    try:
        lmp.command('run 0 post no')
        t=time.perf_counter()
        for _ in range(2):
            lmp.command('run 0 post no')
        cost=(time.perf_counter()-t)*500.
    finally:
        lmp.close()
    return dict(gb=STUDY_GBS[i]['name'],pot=pot,n_fe=len(data['G']),area_A2=area,
                W_sep_relax_0_Jm2=w,ms_per_eval=cost,ms_per_atom=cost/len(data['G']))


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('calculation',choices=['sites','large'])
    ap.add_argument('--indices',nargs='+',type=int,default=range(7))
    ap.add_argument('--pots',nargs='+',default=POTS)
    ap.add_argument('--out',help='optional new CSV path')
    args=ap.parse_args()
    res=[]
    for i in args.indices:
        rows=probe(i) if args.calculation=='sites' else [large(i,pot) for pot in args.pots]
        print(*rows,sep='\n',flush=True)
        res+=rows
    if args.out:
        with open(args.out,'w',newline='') as f:
            wr=csv.DictWriter(f,fieldnames=list(res[0]))
            wr.writeheader()
            wr.writerows(res)
