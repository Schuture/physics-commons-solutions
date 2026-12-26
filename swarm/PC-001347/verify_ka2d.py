#!/usr/bin/env python3
"""Independent brute-force Python verifier for 2D ternary Kob-Andersen periodic crystals."""
import json, math, sys
import numpy as np

EPS = np.array([
    [1.0,  1.5,  0.75],
    [1.5,  0.5,  1.5 ],
    [0.75, 1.5,  0.75],
], dtype=np.float64)
SIG = np.array([
    [1.0,  0.8,  0.9 ],
    [0.8,  0.88, 0.8 ],
    [0.9,  0.8,  0.94],
], dtype=np.float64)
C0 =  0.04049023795
C2 = -0.00970155098
C4 =  0.00062012616
RCUT_FAC = 2.5

def pair_energy_all_images(cell_ax_bx_by, types, s_frac):
    """Brute-force exact sum over all integer lattice shifts within r_cut = 2.5 * sigma_ab."""
    ax, bx, by = map(float, cell_ax_bx_by)
    H = np.array([[ax, bx], [0.0, by]], dtype=np.float64)
    A = abs(ax * by)
    types = np.asarray(types, dtype=np.int64)
    s = np.asarray(s_frac, dtype=np.float64).reshape(-1, 2) % 1.0
    n = len(types)
    rc_max = 2.5 * SIG.max()

    # Exact conservative shift bounds using reciprocal lattice heights
    a1 = H[:, 0]; a2 = H[:, 1]
    h1 = A / np.linalg.norm(a2)
    h2 = A / np.linalg.norm(a1)
    # Extra margin +2 for fractional difference in [-1, 1]
    n1max = int(math.ceil(rc_max / h1)) + 2
    n2max = int(math.ceil(rc_max / h2)) + 2

    # Build grid of shifts (n1, n2)
    n1s = np.arange(-n1max, n1max + 1)
    n2s = np.arange(-n2max, n2max + 1)
    G1, G2 = np.meshgrid(n1s, n2s, indexing='ij')
    G1 = G1.ravel(); G2 = G2.ravel()
    T = G1[:, None] * a1[None, :] + G2[:, None] * a2[None, :]  # (M, 2)

    r_pos = (H @ s.T).T  # (n, 2)
    E_tot = 0.0
    grad_cart = np.zeros((n, 2), dtype=np.float64)
    vir = np.zeros((2, 2), dtype=np.float64)

    for i in range(n):
        ti = types[i]
        for j in range(n):
            tj = types[j]
            sg = SIG[ti, tj]
            ep = EPS[ti, tj]
            rc = RCUT_FAC * sg
            d = (r_pos[j] - r_pos[i])[None, :] + T  # (M, 2)
            r2 = d[:, 0]**2 + d[:, 1]**2
            if i == j:
                mask = (r2 > 1e-18) & (r2 < rc * rc)
            else:
                mask = (r2 < rc * rc)
            if not np.any(mask):
                continue
            r2m = r2[mask]
            dm = d[mask]
            x2 = r2m / (sg * sg)
            ix2 = 1.0 / x2
            ix6 = ix2**3
            ix12 = ix6**2
            v = 4.0 * ep * (ix12 - ix6 + C0 + C2 * x2 + C4 * x2 * x2)
            w = 4.0 * ep / (sg * sg) * (-12.0 * ix12 * ix2 + 6.0 * ix6 * ix2 + 2.0 * C2 + 4.0 * C4 * x2)
            E_tot += 0.5 * float(np.sum(v))
            fvec = (w[:, None] * dm)  # dV/dr * d_hat
            grad_cart[j] += 0.5 * fvec.sum(axis=0)
            grad_cart[i] -= 0.5 * fvec.sum(axis=0)
            vir += 0.5 * (fvec.T @ dm)

    stress = vir / A
    return E_tot, grad_cart, stress, A

def check_jsonl(path, max_n=20):
    max_de = 0.0
    max_g = 0.0
    max_ds = 0.0
    cnt = 0
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line: continue
            rec = json.loads(line)
            E, gc, st, A = pair_energy_all_images(rec['cell'], rec['types'], rec['s'])
            de = abs(E - rec['energy'])
            gn = float(np.max(np.abs(gc)))
            ds = float(max(abs(st[0,0]-rec['stress'][0]), abs(st[0,1]-rec['stress'][1]), abs(st[1,1]-rec['stress'][2])))
            max_de = max(max_de, de)
            max_g = max(max_g, gn)
            max_ds = max(max_ds, ds)
            cnt += 1
            if cnt >= max_n: break
    print(f"verified {cnt} records: max|dE|={max_de:.3e}, max|grad|={max_g:.3e}, max|dstress|={max_ds:.3e}")

if __name__ == "__main__":
    if len(sys.argv) > 1:
        check_jsonl(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 50)
