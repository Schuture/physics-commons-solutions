"""Tighten best random structures and test extra seeds.

This is a second pass, separate from the random-start spread. The supplied
energies can be checked directly from the final coordinates. Re-running with
the same inputs is resumable.
"""
from __future__ import annotations

import argparse
import csv
import time

import numpy as np
from validate_stgb import find_h_voids_in_gb, relax_atoms
from prepare_cells import DATA, POTS, STUDY_GBS, cellfile
from search import coverage, keyname, POOLS
from relaxation import Engine, minimize, distances, finish_cartesian
from run_plan import records
from posted_cut import related

REFINED = DATA/'refined'
OTHER = {'pace':'nqc','nqc':'pace'}
VERSION = 2
REQUIRED={r['key']:r['starts'] for r in records()}
with (DATA/'posted_energies.csv').open() as file:
    POSTED_G = {(r['gb'],r['pot'],int(r['n_h'])):float(r['pe_eq_minus_clean_eV'])
                for r in csv.DictReader(file)}


def valid(x, nfe, box, f, tol=0.00401):
    d = distances(x,nfe,box)
    return (d['fe_fe']>=1.95 and d['fe_h']>=1.15 and
            (d['h_h'] is None or d['h_h']>=1.10) and d['max_nearest_fe']<=2.5
            and f<=tol and np.isfinite(x).all())


def pool_info(p, nfe, box):
    with np.load(p) as a:
        en, x, f = a['energy'],a['final'],a['fmax']
    ok = np.array([valid(pos,nfe,box,force) for pos,force in zip(x,f)])
    assert ok.any() and np.isfinite(en).all(), p
    i = np.argmin(np.where(ok,en,np.inf))
    return int(i),x[i],en,ok


def voids(label,fe,box,z,n):
    """Also try the submitted grid recipe, with the same H counts and Fe reference."""
    i = int(label[1:])
    if label[0]=='B':
        widths = [(1.8,1.05)]
    elif i==6:
        widths = [(2.2,1.4),(2.5,1.25)]
    else:
        widths = [(2.,STUDY_GBS[i]['merge_d_h']),(2.5,.75)]
    for width, spacing in widths:
        h = find_h_voids_in_gb(fe,box,z,max(coverage(label)),width,spacing)
        if len(h)>=max(coverage(label)):
            return np.vstack([fe,h[:n]])
    raise ValueError(f'cannot reproduce void seed for {label}')


def parse_key(key):
    label,pot,tag = key.split('_')
    return label,pot,tag[0],int(tag[1:])


def refine(engine,key,ready_only=False):
    label,pot,branch,n = parse_key(key)
    main = POOLS / (key+'.npz')
    output = REFINED / (key+'.npz')
    src = [('own',main)]
    if pot in OTHER:
        src.append(('other',POOLS/(keyname(label,OTHER[pot],branch,n)+'.npz')))
    # Equal loading on symmetry-related faces. The other clean half can be
    # reflected, with an extra y reflection for the twist. Use these seeds
    # only in the tight pass, never in the random-start spread.
    if (label in ['G0','G1','G2','G3','G5'] and branch in 'LU' and
            2*n in coverage(label)):
        side = 'U' if branch=='L' else 'L'
        src.append(('mirror',POOLS/(keyname(label,pot,side,n)+'.npz')))
        if pot in OTHER:
            src.append(('mirror_other',POOLS/(keyname(label,OTHER[pot],side,n)+'.npz')))
    cuts=related(label,pot,branch,n)
    if any(not file.is_file() for _,file in cuts):
        if ready_only:
            return
        raise FileNotFoundError('Run posted_cut.py first to check the posted products')
    if ready_only:
        for kind,p in src:
            if not p.is_file():
                return
            with np.load(p) as a:
                if len(a['energy'])<REQUIRED.get(p.stem,1):
                    return
    inputs=[p for _,p in src]+[p for _,p in cuts]
    if output.exists() and all(output.stat().st_mtime > p.stat().st_mtime for p in inputs):
        with np.load(output) as done:
            if ('version' in done and int(done['version'])==VERSION and done['valid'][0]):
                return
    with np.load(cellfile(label,pot)) as c:
        fe,box,z = c[branch],c['box'],float(c['z'])
        e0 = float(c['e'+branch])
        if any(kind=='mirror' for kind,_ in src):
            assert len(fe)==len(c[side]) and abs(c['eL']-c['eU'])<1e-5
    starts = []
    for kind,p in src:
        i, x, en, ok = pool_info(p,len(fe),box)
        if kind.startswith('mirror'):
            x[:,2] = fe[:,2].mean() + x[:len(fe),2].mean() - x[:,2]
            if label=='G3':
                x[:,1] = (-x[:,1]) % box[1]
        starts.append((kind,i,x))
    for total,cut in cuts:
        with np.load(cut) as ref:
            if bool(ref['compatible']):
                assert ref[branch].shape==(len(fe)+n,3)
                starts.append(('posted_cut',-total,ref[branch]))
    if branch=='G':
        starts.append(('void',-1,voids(label,fe,box,z,n)))
    names, indices, energies, forces, positions, evals, initial, good = ([] for _ in range(8))
    resets=[]
    cartesian_evals=0
    for kind,i,x in starts:
        # If all three GB candidates miss a lower posted state, try to
        # recover that basin with the original CG trajectory, then tighten.
        if kind=='void_cg':
            typ = np.r_[np.ones(len(fe),int),np.full(n,2,int)]
            kwargs = dict(ftol=1e-4,maxiter=250) if label=='G6' else dict(ftol=1e-5,maxiter=400)
            _,_,x,_ = relax_atoms(pot,box,x,typ,pbc='p p f',**kwargs)
        blocks=[40]*8+[30] if (label,pot)==('G6','kumar') else [350]
        y,ne=x,0
        for block in blocks:
            e,y,f,nev,nit=minimize(engine,y,len(fe),box,tol=5e-5,limit=block)
            ne+=nev
            if f<=5e-5 or nit==0:
                break
        # Give the best accepted random candidate an additional opportunity
        # to meet the tight cutoff if the long search stalls.
        nr=0
        if kind=='own':
            while f>1e-4 and nr<5:
                e,y,f,nev,nit=minimize(engine,y,len(fe),box,tol=5e-5,limit=40)
                ne+=nev
                nr+=1
                if nit==0:
                    break
            if f>1.e-4:
                for attempt in range(4):
                    e,y,f,nc=finish_cartesian(engine,y,len(fe),box,attempt=attempt)
                    cartesian_evals+=nc
                    ne+=nc
                    if f<=1.e-4:
                        break
        resets.append(nr)
        accepted = valid(y,len(fe),box,f,1e-4)
        if not accepted:
            print('excluded',key,kind,i,f,distances(y,len(fe),box),flush=True)
        names.append(kind)
        indices.append(i)
        energies.append(e)
        positions.append(y)
        forces.append(f)
        evals.append(ne)
        initial.append(x)
        good.append(accepted)
        if kind=='void' and label[0]=='G' and min(np.where(good,energies,np.inf))-e0 > (
                POSTED_G[(STUDY_GBS[int(label[1:])]['name'],pot,n)]+1e-4):
            starts.append(('void_cg',-1,x))
    if not any(good):
        raise ValueError(key)
    selected = np.argmin(np.where(good,energies,np.inf))
    tmp = output.with_suffix('.partial.npz')
    np.savez_compressed(tmp,version=VERSION,source=names,index=indices,energy=energies,fmax=forces,
                        start=initial,final=positions,evals=evals,valid=good,pick=selected,reset_count=resets,
                        cartesian_evals=cartesian_evals)
    tmp.replace(output)
    print(key,names[selected],round(energies[selected],7),round(max(forces),7),sum(evals),flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--pots',nargs='+',default=POTS)
    parser.add_argument('--labels',nargs='+')
    parser.add_argument('--ready-only',action='store_true')
    args = parser.parse_args()
    REFINED.mkdir(exist_ok=True)
    t0 = time.process_time()
    for pot in args.pots:
        eng = Engine(pot)
        for p in sorted(POOLS.glob(f'*_{pot}_*.npz')):
            if '.' in p.stem:
                continue
            if args.labels and p.stem.split('_')[0] not in args.labels:
                continue
            refine(eng,p.stem,args.ready_only)
        eng.close()
    print('CPU seconds',round(time.process_time()-t0,2))


if __name__ == '__main__':
    main()
