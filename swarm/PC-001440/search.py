"""Independent multistart relaxation of the intact interface, separated faces and single-H tests.

Pool keys identify the clean cell, potential, geometry (G, L, U or F) and H count.
The same clean cell and count can be used for multiple partitions. Seeds do
not depend on job order. PACE and NQC start from matched initial structures.
"""
from __future__ import annotations
import argparse
import time
import numpy as np
from prepare_cells import (BULK, POTS, DATA, FACETS, LARGE, STUDY_GBS, INPUTS,
                           cellfile)
from relaxation import Engine, minimize, distances, tree

POOLS = DATA/'pools'
MASTER = 144021


def sites(fe, box, z, branch, n, seed):
    """Random interstitial starts or exposed adsorption sites in the full xy cell."""
    rng = np.random.default_rng(seed)
    t = tree(fe,box)
    area = np.prod(box[:2])
    if branch == 'G':
        # Different void biases and widths, including narrow starts at the GB.
        width = rng.choice([1.55,2.0,2.4])
        pts = rng.uniform([0.,0.,z-width],[*box[:2],z+width],
                          (max(4000,int(area*135)),3))
        d = t.query(pts)[0]
        ok = (d>1.30)
        pts, d = pts[ok], d[ok]
        temp = rng.choice([.014,.032,.067,.11])
        base = d - rng.uniform(.005,.08)*np.abs(z-pts[:,2]) + temp*rng.gumbel(size=len(d))
        spacing = rng.uniform(1.60,2.15)
    else:
        # Draw lateral coordinates and lower H until the first Fe sphere is
        # reached. Top of L or F, bottom of U. No top-plane grid restriction.
        sign = -1 if branch=='U' else 1
        count = 1 if branch=='F' else max(500, int(area*16))
        xy = rng.random((count,2))*box[:2]
        z0 = np.max(sign*fe[:,2])
        side = fe[sign*fe[:,2]>z0-3.5]
        radii = rng.uniform(1.57,1.94,size=count)
        zz = np.full(count,z0-0.45)
        for p in side:
            delta = xy-p[:2]
            delta -= np.rint(delta/box[:2])*box[:2]
            dz2 = radii**2-np.sum(delta**2,axis=1)
            zz = np.maximum(zz,np.where(dz2>0,sign*p[2]+np.sqrt(np.maximum(dz2,0)),z0-.45))
        pts = np.column_stack([xy,sign*zz])
        if branch=='F':
            return pts
        d = t.query(pts,k=5)[0]
        coord = np.exp(-((d-1.78)/0.26)**2).sum(axis=1)
        base = coord + rng.choice([.08,.18,.40,.8])*rng.gumbel(size=count)
        spacing = rng.uniform(1.95,2.65)
    best = []
    sep = np.full(len(pts),np.inf)
    for _ in range(n):
        # Greedy exclusion with periodic lateral distances and a soft shoulder.
        s = min(spacing,sep.max())
        if s<1.25:
            raise RuntimeError("no space to put H")
        idx = np.argmax(np.where(sep>=s,base-0.4*np.maximum(0.,spacing+0.35-sep),-np.inf))
        pt = pts[idx]
        best.append(pt)
        d = pts-pt
        d[:,:2] -= np.rint(d[:,:2]/box[:2])*box[:2]
        sep = np.minimum(sep,np.linalg.norm(d,axis=1))
    return np.array(best)


def seed_for(label, pot, branch, n, trial):
    return [MASTER, 'FGB'.index(label[0]), int(label[1:]), POTS.index('pace' if pot=='nqc' else pot),
            'FGLU'.index(branch), n, trial]


def keyname(label,pot,branch,n):
    return f'{label}_{pot}_{branch}{n}'


def run_pool(engine, label, pot, branch, n, starts):
    key = keyname(label,pot,branch,n)
    file = POOLS/(key+'.npz')
    fields = ('energy','fmax','evals','steps','start','final')
    if file.exists():
        with np.load(file) as data:
            rows = [list(data[k]) for k in fields]
    else:
        rows = [[] for k in fields]
    if len(rows[0])>=starts:
        return
    t,tc = time.monotonic(), time.process_time()
    with np.load(cellfile(label,pot)) as c:
        fe,box,z,e0 = c[branch],c['box'],float(c['z']),float(c['e'+branch])
    for r in range(len(rows[0]),starts):
        h = sites(fe,box,z,branch,n,seed_for(label,pot,branch,n,r))
        x = np.vstack([fe,h])
        tol = 0.0002 if branch=='F' else 0.004
        e,y,f,ne,it = minimize(engine,x,len(fe),box,tol=tol,limit=140)
        d = distances(y,len(fe),box)
        if (d['fe_fe']<1.95 or d['fe_h']<1.15 or (d['h_h'] or 10)<1.10 or
                d['max_nearest_fe']>2.5 or f>tol*1.05):
            print('check',key,r,d,f,flush=True)
        for col,val in zip(rows,(e,f,ne,it,h,y)):
            col.append(val)
        # Save partial progress for costly cells, and never expose an incomplete zip.
        if r+1==starts or len(fe)>250 or (r+1)%4==0:
            temp = file.with_suffix('.partial.npz')
            np.savez_compressed(temp,**dict(zip(fields,rows)))
            temp.replace(file)
    print(key,starts,round(min(rows[0])-e0,7),round(max(rows[0])-e0,6),
          'trap',round(BULK[pot]['E_ins_T_eV']-(min(rows[0])-e0)/n,6),
          'maxF',round(max(rows[1]),6),'evals',sum(rows[2]),
          'wall/cpu',round(time.monotonic()-t,2),round(time.process_time()-tc,2),flush=True)


def coverage(label):
    i = int(label[1:])
    return [LARGE[i]] if label[0]=='B' else INPUTS[STUDY_GBS[i]['name']]['nH']


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--labels',nargs='+',default=['F'+h for h in FACETS])
    ap.add_argument('--pots',nargs='+',default=POTS)
    ap.add_argument('--starts',type=int,default=16)
    ap.add_argument('--side',nargs='+',default=['G','L','U'])
    ap.add_argument('--counts',nargs='+',type=int)
    ap.add_argument('--flip',action='store_true')
    args = ap.parse_args()
    POOLS.mkdir(exist_ok=True)
    for pot in args.pots:
        engine = Engine(pot)
        for label in args.labels:
            if label[0]=='F':
                run_pool(engine,label,pot,'F',1,args.starts)
                continue
            for total in reversed(coverage(label)):
                if args.counts and total not in args.counts:
                    continue
                for side in args.side:
                    k = total//2 if (side=='L') != args.flip else total-total//2
                    run_pool(engine,label,pot,side,total if side=='G' else k,args.starts)
        engine.close()


if __name__=='__main__':
    main()
