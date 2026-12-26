"""Rebuild the clean Fe reference cells at the posted shifts, keeping the Fe partition fixed.

The lower and upper slabs retain the same coordinates and axis orientations as
the intact slab. All three use periodic x,y and nonperiodic z. No grips.
"""
from pathlib import Path
import argparse
import json
import time

import numpy as np
from general_gb_study import STUDY_GBS, build_raw_pair, _shift_half_plane
from validate_stgb import (assemble_2gb_shifted, SURFACE_SPECS, generate_bcc_oriented_slab,
                           EV_A2_TO_JM2, relax_atoms)

DATA = Path(__file__).resolve().parent / "data"
CELLS = DATA / "cells"
BULK = json.loads((DATA / "bulk_cache.json").read_text())
INPUTS = json.loads((DATA / "search_inputs.json").read_text())
POTS = ('pace','nqc','wen','kumar')
FACETS = ('112','210','100','110','111','310','410','430')
LARGE = {4: 72, 5: 59}  # Only the four H-loaded large cases in the posted study.


def cellfile(label, pot):
    fe_pot = 'pace' if pot == 'nqc' else pot
    return CELLS / f"{label}_{fe_pot}.npz"


def slab(pot, b, p, ftol=1e-5, maxiter=500):
    pe, _, x, _ = relax_atoms(pot, b, p, np.ones(len(p), int), pbc='p p f',
                                ftol=ftol, maxiter=maxiter)
    return pe, x


def facet(hkl, pot):
    e1, e2, e3, nx, ny, nz = SURFACE_SPECS[f'({hkl})']
    p, b = generate_bcc_oriented_slab(e1, e2, e3, BULK[pot]['a0_A'], nx, ny, nz)
    p = _shift_half_plane(p, b)
    assert len(set(np.unique(p[:,2].round(5), return_counts=True)[1])) == 1
    p[:,2] += 8.
    b[2] += 16.
    e, p = slab(pot,b,p,1.e-6)
    return dict(box=b, F=p, eF=e, z=p[:,2].max())


def bicrystal(idx, pot, large=False):
    spec = STUDY_GBS[idx]
    dx, dy, gap = INPUTS[spec['name']]['shifts'][pot]
    key = 'large' if large else 'small'
    a = BULK[pot]['a0_A']
    p1,b1,p2,b2,trimmed = build_raw_pair(spec,a,key)
    assert np.allclose(b1[:2], b2[:2])
    dx *= spec['small'][0] / spec[key][0]
    dy *= spec['small'][1] / spec[key][1]
    if trimmed:
        p1[:,:2] = (p1[:,:2] + b1[:2]*[dx,dy]) % b1[:2]
        p1[:,2] += b2[2]+gap+8.
        p2[:,2] += 8.
        p = np.vstack((p2,p1))
        b = np.array([*b1[:2],b2[2]+b1[2]+gap+16.])
        z = b2[2]+0.5*gap+8.
        if not large:
            _,p = slab(pot,b,p,1.e-5,350)
    else:
        p,b,z = assemble_2gb_shifted(p1,b1,dx,dy,gap,spec['mirror'],p2,b2)
        if not large:
            _,b,p,_ = relax_atoms(pot,b,p,np.ones(len(p),int),relax_box_mode="z",
                                    ftol=1e-5,maxiter=350)
            z = 0.5*b[2]
        half_vac = 8. if large else 9.
        p[:,2] = p[:,2] % b[2] + half_vac
        b[2] += 2*half_vac
        z += half_vac
    eg, g = slab(pot,b,p,1.e-4 if large else 1.e-6,150 if large else 500)
    el, l = slab(pot,b,g[g[:,2]<z],1.e-4 if large else 1.e-5,120 if large else 350)
    eu, u = slab(pot,b,g[g[:,2]>=z],1.e-4 if large else 1.e-5,120 if large else 350)
    assert len(l)+len(u)==len(g)
    return dict(box=b,G=g,L=l,U=u,eG=eg,eL=el,eU=eu,z=z)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--labels', nargs='+', default=[f'G{i}' for i in [0,2,5,1,3,4,6]]
                    + ['F'+s for s in FACETS] + [f'B{i}' for i in LARGE])
    ap.add_argument('--pots', nargs='+', default=['pace','wen','kumar'])
    args = ap.parse_args()
    CELLS.mkdir(exist_ok=True)
    for pot in args.pots:
        for label in args.labels:
            if pot == 'nqc' or (label[0]=='B' and pot!='pace'):
                continue
            path = cellfile(label,pot)
            if path.exists():
                continue
            t0 = time.monotonic()
            if label.startswith('F'):
                data = facet(label[1:],pot)
                print(label,pot,len(data['F']),data['eF'],round(time.monotonic()-t0,2),flush=True)
            else:
                data = bicrystal(int(label[1:]),pot,label[0]=='B')
                w = (data['eL']+data['eU']-data['eG'])*EV_A2_TO_JM2/np.prod(data['box'][:2])
                print(label,pot,len(data['L']),len(data['U']),w,round(time.monotonic()-t0,2),flush=True)
            np.savez_compressed(path, **data)


if __name__ == '__main__':
    main()
