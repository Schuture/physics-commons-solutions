#!/usr/bin/env python3
"""Classify discovered solid CH4 candidates using spglib + Steinhardt (Q4, Q6) + CN + orientational order."""
import json, sys
import numpy as np
import spglib
from scipy.special import sph_harm_y

def classify_com(cell_cols, cent_cart, symprec=0.25):
    lattice = np.array(cell_cols, dtype=float)
    inv_lat = np.linalg.inv(lattice)
    frac = (np.array(cent_cart, dtype=float) @ inv_lat) % 1.0
    nums = [6] * len(frac)
    ds = spglib.get_symmetry_dataset((lattice, frac, nums), symprec=symprec)
    if ds is None:
        return "P1", 1
    return ds.international, ds.number

def classify_mol(cell_cols, cent_cart, rep_q, symprec=0.25):
    lattice = np.array(cell_cols, dtype=float)
    inv_lat = np.linalg.inv(lattice)
    s = 1.09 / np.sqrt(3.0)
    tet = np.array([[s,s,s],[s,-s,-s],[-s,s,-s],[-s,-s,s]])
    coords, nums = [], []
    for pos, q in zip(cent_cart, rep_q):
        w, x, y, z = q
        p = np.array(pos, dtype=float)
        coords.append(p); nums.append(6)
        for v in tet:
            t = 2.0 * np.cross([x,y,z], v)
            coords.append(p + v + w*t + np.cross([x,y,z], t))
            nums.append(1)
    frac = (np.array(coords) @ inv_lat) % 1.0
    ds = spglib.get_symmetry_dataset((lattice, frac, nums), symprec=symprec)
    if ds is None:
        return "P1", 1
    return ds.international, ds.number

def steinhardt(cell, cent, rcut=4.8):
    H = np.array(cell, float)
    cent = np.array(cent, float)
    N = len(cent)
    vecs = []
    for i in range(N):
        vi = []
        for j in range(N):
            d0 = cent[j] - cent[i]
            for ix in range(-2, 3):
                for iy in range(-2, 3):
                    for iz in range(-2, 3):
                        if i == j and ix == 0 and iy == 0 and iz == 0:
                            continue
                        d = d0 + np.array([ix, iy, iz]) @ H
                        r = np.linalg.norm(d)
                        if 0.5 < r < rcut:
                            vi.append(d)
        vecs.append(vi)
    cns = [len(v) for v in vecs]
    def ql(l):
        qsum = 0.0
        for v in vecs:
            if not v:
                continue
            v = np.array(v)
            r = np.linalg.norm(v, axis=1)
            th = np.arccos(np.clip(v[:,2] / r, -1.0, 1.0))
            ph = np.arctan2(v[:,1], v[:,0])
            s = sum(abs(sph_harm_y(l, m, th, ph).mean())**2 for m in range(-l, l+1))
            qsum += np.sqrt(4.0*np.pi/(2*l+1) * s)
        return qsum / N
    return float(np.mean(cns)), float(ql(4)), float(ql(6))

def label_motif(cn, q4, q6):
    # Closest ideal lattice motif by Euclidean distance in (Q4, Q6)
    refs = {
        "FCC": (0.191, 0.575, 12.0),
        "HCP": (0.097, 0.485, 12.0),
        "BCC": (0.036, 0.511, 14.0),
        "SC":  (0.764, 0.354, 6.0),
    }
    best_k, best_d = "other", 1e9
    for k, (rq4, rq6, rcn) in refs.items():
        d = np.hypot(q4 - rq4, q6 - rq6) + 0.015 * abs(cn - rcn)
        if d < best_d:
            best_d = d; best_k = k
    return best_k if best_d < 0.10 else "dist/other"

def main():
    for path in sys.argv[1:]:
        data = json.load(open(path))
        cands = data["candidates"]
        print(f"\n=== {path}: qH={data['qH']}, T={data['T']} K, P={data['P_GPa']} GPa, Trotter P={data['Trotter_P']}, mode={data['mode']} (N_cand={len(cands)}) ===")
        motifs = {}
        print(f"{'rk':>2} {'id':>3} {'Z':>1} {'U(K)':>8} {'V(A3)':>6} {'<L>':>5} {'Lmin':>5} {'Lmax':>5} {'sig':>5} {'CN':>4} {'Q4':>5} {'Q6':>5} {'motif':>10} {'SG(0.25)':>9} {'SG(0.5)':>9}")
        for i, c in enumerate(cands[:15]):
            cn, q4, q6 = steinhardt(c["cell"], c["cent"], 4.8)
            motif = label_motif(cn, q4, q6)
            sg25, _ = classify_com(c["cell"], c["cent"], 0.25)
            sg50, _ = classify_com(c["cell"], c["cent"], 0.50)
            c["cn"], c["q4"], c["q6"], c["motif"], c["sg25"], c["sg50"] = cn, q4, q6, motif, sg25, sg50
            print(f"{i+1:2d} {c['id']:3d} {c['Z']:1d} {c['U_pm']:8.2f} {c['V_pm']:6.2f} {c['L_mean']:5.3f} {c['L_min']:5.3f} {c['L_max']:5.3f} {c['sig_tr']:5.3f} {cn:4.1f} {q4:5.3f} {q6:5.3f} {motif:>10s} {sg25:>9s} {sg50:>9s}")
        for c in cands[:30]:
            cn, q4, q6 = steinhardt(c["cell"], c["cent"], 4.8)
            m = label_motif(cn, q4, q6)
            motifs[m] = motifs.get(m, 0) + 1
        print("  Top-30 motif counts:", motifs)

if __name__ == "__main__":
    main()
