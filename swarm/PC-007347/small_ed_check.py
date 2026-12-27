#!/usr/bin/env python3
"""Compare the ED engine with a product-basis calculation at L=8 and 10.

Uses all m=0 product states for H, S^2 and four operators. Builds momentum
states by explicit group averaging and T4 via lowering the highest component.
The production code takes real parts, so check the complex matrices first.
"""
import itertools
import math

import numpy as np
from scipy.sparse import csr_matrix

import su2_eth_ed as ed


def product_operators(L):
    states = [sum(1 << i for i in bits)
              for bits in itertools.combinations(range(L), L//2)]
    index = {s: i for i, s in enumerate(states)}
    dim = len(states)
    I = np.eye(dim)
    z = np.array([[((s >> i) & 1)-.5 for s in states] for i in range(L)])

    def bond(i, j):
        # S_i.S_j = swap/2 - I/4.
        mask = (1 << i) | (1 << j)
        swap = [index[s if z[i,c] == z[j,c] else s ^ mask] for c, s in enumerate(states)]
        return .5*I[swap] - .25*I

    s2 = .75*L*I + 2*sum(bond(i,j) for i,j in itertools.combinations(range(L),2))
    near = [bond(i,(i+1)%L) for i in range(L)]
    far = [bond(i,(i+2)%L) for i in range(L)]
    b = sum(3*np.diag(z[i]*z[(i+1)%L])-near[i] for i in range(L))
    v = sum(near[i]*z[(i+2)%L] + near[(i+1)%L]*z[i] for i in range(L))
    # T^(4)_4 on four sites is the product of four raising operators.
    t = np.zeros((16, 16))
    t[15,0] = 1
    lower = np.zeros_like(t)
    for q in range(16):
        for bit in range(4):
            if (q >> bit) & 1:
                lower[q ^ (1 << bit), q] = 1
    for q in range(4, 0, -1):
        t = (lower@t - t@lower) / math.sqrt((4+q)*(4-q+1))
    four = np.zeros_like(I)
    for first in range(L):
        bits = [(first+i)%L for i in range(4)]
        enc = [sum(((p >> i) & 1) << bits[i] for i in range(4)) for p in range(16)]
        for col, s in enumerate(states):
            pattern = enc.index(s & enc[15])
            for new in np.flatnonzero(t[:, pattern]):
                row = index[s ^ enc[pattern] ^ enc[new]]
                four[row,col] += t[new,pattern]
    return index, {"H": -sum(near)-3*sum(far), "A": -sum(near)/math.sqrt(3*L),
                   "B": b/math.sqrt(6*L), "S2": s2, "T4": four/math.sqrt(L),
                   "V1": v/math.sqrt(L)}


def explicit_basis(index, reps, nk, z, L):
    mask = (1 << L) - 1
    mat = np.zeros((len(index), len(reps)), complex)
    for col, r in enumerate(reps):
        s = int(r)
        for n in range(L):
            phase = np.exp(2j * np.pi * nk*n/L)
            mat[index[s],col] += phase
            mat[index[s ^ mask],col] += z*phase
            s = ((s << 1) & mask) | (s >> (L-1))
    return mat / np.linalg.norm(mat, axis=0)


def run(L):
    index, full = product_operators(L)
    reps, periods, flips = ed.enumerate_M0_reps(L)
    full_basis = []
    energies = []
    errors = {}

    def compare(name, a, b):
        err = float(np.max(abs(a-b), initial=0.))
        if not np.isfinite(err) or err > 1e-10:
            raise ValueError(f"L={L}, {name}: max error {err}")
        errors[name] = max(errors.get(name, 0.), err)

    # Include the special and reflected blocks as a check on completeness.
    for nk in range(L):
        bases = {}
        for z in (-1, 1):
            sr, sn, W = ed.build_sector_basis(L, nk, z, reps, periods, flips)
            U = explicit_basis(index, sr, nk, z, L) @ W.toarray()
            bases[z] = (sr, sn, W, U)
            full_basis.append(U)
            if not len(sr):
                continue

            def project(entries):
                rows, cols, vals = entries
                m = csr_matrix((vals, (rows, cols)), shape=(len(sr),len(sr)))
                return (W.conj().T @ m @ W).toarray()

            def pair(dist, mode):
                return project(ed.build_bond_matrix_complex(L,nk,z,sr,sn,dist,mode))

            m1 = pair(1,0)
            mats = {"H": -m1-3*pair(2,0), "A": -m1/math.sqrt(3*L),
                    "B": pair(1,1)/math.sqrt(6*L), "S2": pair(0,2),
                    "T4": project(ed.build_T4_matrix_complex(L,nk,z,sr,sn))/math.sqrt(70*L)}
            for name, obj in mats.items():
                compare(name, full[name]@U, U@obj)
                compare("imag", obj.imag, 0.)
            energies.extend(np.linalg.eigvalsh(mats["H"].real))

        a, n, Wa, Ua = bases[-1]
        b, m, Wb, Ub = bases[+1]
        if len(a) and len(b):
            rows, cols, vals = ed.build_V1_matrix_complex(L,nk,-1,a,n,b,m)
            v = csr_matrix((vals, (rows,cols)), shape=(len(a),len(b)))
            v = (Wa.conj().T @ v @ Wb).toarray() / math.sqrt(L)
            compare("V1", full["V1"] @ Ub, Ua @ v)
            compare("V1", full["V1"] @ Ua, Ub @ v.conj().T)
            compare("imag", v.imag, 0.)
    basis = np.concatenate(full_basis, axis=1)
    compare("basis", basis@basis.conj().T, np.eye(len(index)))
    compare("spectrum", np.sort(energies), np.linalg.eigvalsh(full["H"]))

    # Full permutation-symmetric beta=0 means, before momentum selection.
    ev, V = np.linalg.eigh(full["S2"])
    for s in range(L//2+1):
        U = V[:, np.isclose(ev,s*(s+1))]
        for name, exact in (("A", (.75*L-s*(s+1))/math.sqrt(3)),
                            ("B", -s*(s+1)/math.sqrt(6))):
            avg = np.trace(U.T @ full[name] @ U) / U.shape[1] / math.sqrt(L)
            compare("sector_mean", avg, exact/(L*(L-1)))
    print(f"L={L}, dimension={len(index)}, max abs differences")
    print("  " + ", ".join(f"{k}={v:.3g}" for k,v in sorted(errors.items())))


if __name__ == "__main__":
    for size in (8, 10):
        run(size)
