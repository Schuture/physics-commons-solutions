"""Replay selected posted cuts to check assignments and recover extra seeds.

Some random surface searches missed lower posted sums. Here we replay the
old CG and cleavage recipe, checking the Fe counts before admitting a seed.
These deterministic inputs are excluded from estimates of random spread.
"""
from __future__ import annotations
import csv
import numpy as np
from scipy.spatial import cKDTree
from prepare_cells import DATA, cellfile, STUDY_GBS
from search import coverage
from validate_stgb import find_h_voids_in_gb, relax_atoms


def replace_distant(fe,h,box,side):
    """Re-seat H beyond the new face using the posted surface grid."""
    sign=1. if side=='L' else -1.
    height=(sign*fe[:,2]).max()
    keep=h[sign*h[:,2]<=height+1.85]
    if len(keep)==len(h):
        return h
    x=np.linspace(0,box[0],max(10,round(box[0]/.45)),endpoint=False)
    y=np.linspace(0,box[1],max(6,round(box[1]/.45)),endpoint=False)
    z=sign*(height+np.array([.35,.75,1.15,1.5]))
    grid=np.stack(np.meshgrid(x,y,z,indexing='ij'),axis=-1).reshape(-1,3)
    pos=fe%box
    d=cKDTree(np.where(pos>=box,0.,pos),boxsize=box).query(grid)[0]
    mask=(d>=1.45)&(d<=2.25)
    grid,d=grid[mask],d[mask]
    while len(keep)<len(h):
        if len(keep):
            dx=grid[:,None,:]-keep[None,:,:]
            dx[:,:,:2]-=np.rint(dx[:,:,:2]/box[:2])*box[:2]
            r=np.linalg.norm(dx,axis=2).min(axis=1)
            score=np.minimum(r,3.)-.5*abs(d-1.75)
        else:
            score=-abs(d-1.75)
        keep=np.vstack([keep,grid[score.argmax()]])
    return keep


CASES=[('G6','pace',12),('G6','nqc',12),('G1','kumar',9),
       ('G1','wen',12),('G2','wen',3),('G5','kumar',5),
       ('G1','pace',9),('G1','nqc',9)]
with (DATA/'posted_energies.csv').open() as f:
    POSTED={(r['gb'],r['pot'],int(r['n_h'])):r for r in csv.DictReader(f)}


def record(label,pot,n):
    return POSTED[STUDY_GBS[int(label[1:])]['name'],pot,n]


def filename(label,pot,n):
    extra='' if label=='G6' and n==12 else f'_{n}'
    return DATA/f'posted_cut_{label}_{pot}{extra}.npz'


def related(label,pot,side,m):
    if side not in 'LU':
        return []
    out=[]
    for name,model,n in CASES:
        if name==label and pot==model:
            r=record(name,model,n)
            count=int(r['n_h_lower' if side=='L' else 'n_h_upper'])
            if count==m:
                out.append((n,filename(name,model,n)))
    return out


def replay(label,pot,n):
    with np.load(cellfile(label,pot)) as c:
        b,z,fe=c['box'],float(c['z']),c['G']
        ref=float(c['eG'])
        cleanL=len(c['L'])
    old=record(label,pot,n)
    k=int(old['n_h_lower'])
    top=max(coverage(label))
    if label=='G6':
        widths=[(2.2,1.4),(2.5,1.25)]
        tol,limit,product_limit=1e-4,250,200
    else:
        widths=[(2.,STUDY_GBS[int(label[1:])]['merge_d_h']),(2.5,.75)]
        tol,limit,product_limit=1e-5,400,350
    for width,spacing in widths:
        h=find_h_voids_in_gb(fe,b,z,top,width,spacing)
        if len(h)>=top:
            break
    assert len(h)>=n
    x=np.vstack([fe,h[:n]])
    types=np.r_[np.ones(len(fe),int),np.full(n,2,int)]
    eg,_,g,_=relax_atoms(pot,b,x,types,pbc='p p f',ftol=tol,maxiter=limit)
    metal=g[:len(fe)]
    low=metal[:,2]<z
    hydrogen=g[len(fe):]
    hydrogen=hydrogen[np.argsort(hydrogen[:,2])]
    row=dict(label=label,pot=pot,n_h=n,clean_lower_Fe=cleanL,posted_recipe_lower_Fe=low.sum(),
           same_count=int(low.sum()==cleanL),posted_G_eV=float(old['pe_eq_minus_clean_eV']),
           replay_G_eV=eg-ref,posted_S_eV=float(old['pe_split_minus_clean_eV']))
    save=dict(G=g,eG=eg,compatible=(low.sum()==cleanL))
    bhalf=b+[0.,0.,8.]
    for side,mask,h in [('L',low,hydrogen[:k]),('U',~low,hydrogen[k:])]:
        m=metal[mask].copy()
        dz=4.-m[:,2].min()
        m[:,2]+=dz
        h=h.copy()
        h[:,2]+=dz
        h=replace_distant(m,h,bhalf,side)
        types=np.r_[np.ones(len(m),int),np.full(len(h),2,int)]
        e,_,y,_=relax_atoms(pot,bhalf,np.vstack([m,h]),types,pbc='p p f',ftol=tol,maxiter=product_limit)
        y[:,2]-=dz
        save[side]=y
        save['e'+side]=e
    row['replay_S_eV']=save['eL']+save['eU']-ref
    print(row,flush=True)
    np.savez_compressed(filename(label,pot,n),**save)
    return row


if __name__=='__main__':
    rows=[]
    for label,pot,n in CASES:
        path=filename(label,pot,n)
        if not path.is_file():
            replay(label,pot,n)
        old=record(label,pot,n)
        with np.load(path) as test, np.load(cellfile(label,pot)) as c:
            e0=float(c['eG'])
            k=int(old['n_h_lower'])
            rows.append(dict(label=label,pot=pot,n_h=n,n_h_lower=k,n_h_upper=n-k,
                clean_lower_Fe=len(c['L']),posted_recipe_lower_Fe=len(test['L'])-k,
                same_count=int(test['compatible']),posted_G_eV=old['pe_eq_minus_clean_eV'],
                replay_G_eV=float(test['eG'])-e0,posted_S_eV=old['pe_split_minus_clean_eV'],
                replay_S_eV=float(test['eL']+test['eU'])-e0))
    with (DATA/'posted_cut_check.csv').open('w',newline='') as f:
        wr=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        wr.writeheader()
        wr.writerows(rows)
