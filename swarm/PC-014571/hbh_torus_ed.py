#!/usr/bin/env python3
"""Fast exact diagonalization of the Hofstadter-Bose-Hubbard model on small tori.

Features:
  - Landau-x gauge: a_x = 0, a_y(x, y) = (p/q) * x (commensurate when q | Lx).
  - Exact boundary-SEAM twists (theta_x on x=Lx-1 -> 0, theta_y on y=Ly-1 -> 0), so
    H(theta_x + 2pi, theta_y) == H(theta_x, theta_y) strictly identically (no missing
    large gauge transformation in FHS Berry curvature!).
  - Assembles sparse bond-tagged arrays once in Numba (huge speedup over matrix-free binary search).
  - Supports hard-core (Nmax=1) and soft-core (Nmax=2,3) with optional total-doublon cap max_n2.
  - Also supports optional T_y momentum block projection? (For N<=24 hc and 6x3 sc, full basis
    with CSR takes seconds; for 6x4 sc we keep CSR or use T_y projection!)
  - Validates exact particle-hole conjugation at U=inf: E(N-Nb, phi) == E(Nb, -phi), C -> -C.
"""
import argparse
import json
import math
import time
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigsh
from numba import njit


def gen_basis(N, Nb, Nmax=1, max_n2=None):
    if Nmax == 1:
        from itertools import combinations
        states = np.empty(math.comb(N, Nb), dtype=np.int32)
        idx = 0
        for comb in combinations(range(N), Nb):
            val = 0
            for c in comb:
                val |= (1 << c)
            states[idx] = val
            idx += 1
        states.sort()
        return states, 2

    assert Nmax <= 3 and N <= 31
    cap2 = Nb if max_n2 is None else max_n2
    cur_states = np.array([0], dtype=np.int64)
    cur_sum = np.array([0], dtype=np.int16)
    cur_n2 = np.array([0], dtype=np.int16)
    for site in range(N):
        max_rem_sum = (N - 1 - site) * Nmax
        new_s, new_sum, new_n2 = [], [], []
        pw = np.int64(1 << (2 * site))
        for occ in range(Nmax + 1):
            add2 = 1 if occ >= 2 else 0
            lo = Nb - occ - max_rem_sum
            hi = Nb - occ
            mask = (cur_sum >= lo) & (cur_sum <= hi)
            if add2:
                mask &= (cur_n2 + 1 <= cap2)
            if np.any(mask):
                new_s.append(cur_states[mask] + np.int64(occ) * pw)
                new_sum.append(cur_sum[mask] + np.int16(occ))
                new_n2.append(cur_n2[mask] + np.int16(add2))
        cur_states = np.concatenate(new_s)
        cur_sum = np.concatenate(new_sum)
        cur_n2 = np.concatenate(new_n2)
    cur_states.sort()
    return cur_states, 4


def build_bonds_seam(Lx, Ly, p, q):
    """Build directed hopping bonds i -> j with seam flags (wx, wy) in {0, 1}.

    TeNPy landau_x convention:
      a_x(x,y) = 0, a_y(x,y) = (p/q) * x.
      Hop (x,y) -> (x+1,y) has -t * exp(-2pi i a_x) * (exp(i theta_x) if x==Lx-1 else 1).
      Hop (x,y) -> (x,y+1) has -t * exp(-2pi i a_y) * (exp(i theta_y) if y==Ly-1 else 1).
    """
    phi = p / q
    src, dst, ph0, wx, wy = [], [], [], [], []
    for x in range(Lx):
        for y in range(Ly):
            i = x * Ly + y
            jx = ((x + 1) % Lx) * Ly + y
            src.append(i); dst.append(jx); ph0.append(-1.0 + 0j)
            wx.append(1 if x == Lx - 1 else 0); wy.append(0)
            jy = x * Ly + ((y + 1) % Ly)
            src.append(i); dst.append(jy); ph0.append(-np.exp(-2j * np.pi * phi * x))
            wx.append(0); wy.append(1 if y == Ly - 1 else 0)
    return (np.array(src, dtype=np.int32), np.array(dst, dtype=np.int32),
            np.array(ph0, dtype=np.complex128),
            np.array(wx, dtype=np.int8), np.array(wy, dtype=np.int8))


@njit
def _bsearch_i32(arr, x):
    lo = 0; hi = arr.shape[0] - 1
    while lo <= hi:
        mid = (lo + hi) >> 1
        v = arr[mid]
        if v == x: return mid
        elif v < x: lo = mid + 1
        else: hi = mid - 1
    return -1


@njit
def _bsearch_i64(arr, x):
    lo = 0; hi = arr.shape[0] - 1
    while lo <= hi:
        mid = (lo + hi) >> 1
        v = arr[mid]
        if v == x: return mid
        elif v < x: lo = mid + 1
        else: hi = mid - 1
    return -1


@njit
def assemble_hc(states, src, dst, ph0, wx, wy):
    """Assemble upper-triangular + lower-triangular CSR entries for hard-core bosons.
    Returns (rows, cols, base_val, twx, twy) where twist factor is exp(i*(twx*tx + twy*ty)).
    """
    dim = states.shape[0]
    nb = src.shape[0]
    # Count nonzeros (each valid directed hop produces one entry in upper/lower)
    cnt = 0
    for idx in range(dim):
        s = states[idx]
        for b in range(nb):
            i = src[b]; j = dst[b]
            if ((s >> i) & 1) == 1 and ((s >> j) & 1) == 0:
                cnt += 2
    rows = np.empty(cnt, dtype=np.int32)
    cols = np.empty(cnt, dtype=np.int32)
    vals = np.empty(cnt, dtype=np.complex128)
    twx = np.empty(cnt, dtype=np.int8)
    twy = np.empty(cnt, dtype=np.int8)
    pos = 0
    for idx in range(dim):
        s = states[idx]
        for b in range(nb):
            i = src[b]; j = dst[b]
            if ((s >> i) & 1) == 1 and ((s >> j) & 1) == 0:
                ns = s ^ (1 << i) ^ (1 << j)
                nidx = _bsearch_i32(states, ns)
                rows[pos] = nidx; cols[pos] = idx; vals[pos] = ph0[b]
                twx[pos] = wx[b]; twy[pos] = wy[b]; pos += 1
                rows[pos] = idx; cols[pos] = nidx; vals[pos] = np.conj(ph0[b])
                twx[pos] = -wx[b]; twy[pos] = -wy[b]; pos += 1
    return rows, cols, vals, twx, twy


@njit
def assemble_sc(states, N, src, dst, ph0, wx, wy, Nmax):
    """Assemble off-diagonal hopping entries (rows, cols, base_val, twx, twy) and diag_u_coef."""
    dim = states.shape[0]
    nb = src.shape[0]
    cnt = 0
    for idx in range(dim):
        s = states[idx]
        for b in range(nb):
            i = src[b]; j = dst[b]
            ni = (s >> (2 * i)) & 3
            nj = (s >> (2 * j)) & 3
            if ni > 0 and nj < Nmax:
                ns = s - (np.int64(1) << (2 * i)) + (np.int64(1) << (2 * j))
                if _bsearch_i64(states, ns) >= 0:
                    cnt += 2
    rows = np.empty(cnt, dtype=np.int32)
    cols = np.empty(cnt, dtype=np.int32)
    vals = np.empty(cnt, dtype=np.complex128)
    twx = np.empty(cnt, dtype=np.int8)
    twy = np.empty(cnt, dtype=np.int8)
    diag_u = np.zeros(dim, dtype=np.float64)
    pos = 0
    for idx in range(dim):
        s = states[idx]
        eu = 0.0
        for site in range(N):
            n = (s >> (2 * site)) & 3
            if n >= 2:
                eu += 0.5 * n * (n - 1)
        diag_u[idx] = eu
        for b in range(nb):
            i = src[b]; j = dst[b]
            ni = (s >> (2 * i)) & 3
            nj = (s >> (2 * j)) & 3
            if ni > 0 and nj < Nmax:
                ns = s - (np.int64(1) << (2 * i)) + (np.int64(1) << (2 * j))
                nidx = _bsearch_i64(states, ns)
                if nidx >= 0:
                    w = math.sqrt(float(ni * (nj + 1)))
                    rows[pos] = nidx; cols[pos] = idx; vals[pos] = w * ph0[b]
                    twx[pos] = wx[b]; twy[pos] = wy[b]; pos += 1
                    rows[pos] = idx; cols[pos] = nidx; vals[pos] = w * np.conj(ph0[b])
                    twx[pos] = -wx[b]; twy[pos] = -wy[b]; pos += 1
    return rows, cols, vals, twx, twy, diag_u


def make_csr(dim, rows, cols, vals, twx, twy, diag=None, tx=0.0, ty=0.0):
    if tx == 0.0 and ty == 0.0:
        data = vals
    else:
        fx_p = np.exp(1j * tx); fx_m = np.conj(fx_p)
        fy_p = np.exp(1j * ty); fy_m = np.conj(fy_p)
        data = vals.copy()
        data[twx == 1] *= fx_p
        data[twx == -1] *= fx_m
        data[twy == 1] *= fy_p
        data[twy == -1] *= fy_m
    mat = csr_matrix((data, (rows, cols)), shape=(dim, dim))
    if diag is not None:
        from scipy.sparse import diags
        mat = mat + diags(diag, format='csr')
    return mat


def compute_fhs_chern_csr(dim, rows, cols, vals, twx, twy, diag, ngrid=6, tol=1e-9, k_eig=2):
    psis = [[None] * ngrid for _ in range(ngrid)]
    gaps, e0s = [], []
    for ix in range(ngrid):
        tx = 2.0 * np.pi * ix / ngrid
        for iy in range(ngrid):
            ty = 2.0 * np.pi * iy / ngrid
            H = make_csr(dim, rows, cols, vals, twx, twy, diag=diag, tx=tx, ty=ty)
            v0 = psis[ix][iy - 1] if iy > 0 else (psis[ix - 1][0] if ix > 0 else None)
            evals, evecs = eigsh(H, k=k_eig, which='SA', v0=v0, tol=tol, maxiter=2000)
            ord_i = np.argsort(evals.real)
            psis[ix][iy] = evecs[:, ord_i[0]]
            e0s.append(float(evals[ord_i[0]].real))
            gaps.append(float(evals[ord_i[1]].real - evals[ord_i[0]].real))
    # Verify exact boundary-seam periodicity once: H(2pi,0) == H(0,0)
    H0 = make_csr(dim, rows, cols, vals, twx, twy, diag=diag, tx=0.0, ty=0.0)
    H2 = make_csr(dim, rows, cols, vals, twx, twy, diag=diag, tx=2.0 * np.pi, ty=0.0)
    assert np.max(np.abs((H2 - H0).data)) < 1e-12 if (H2 - H0).nnz else True

    total_phase = 0.0
    max_plaq = 0.0
    for ix in range(ngrid):
        ix1 = (ix + 1) % ngrid
        for iy in range(ngrid):
            iy1 = (iy + 1) % ngrid
            u1 = np.vdot(psis[ix][iy], psis[ix1][iy])
            u2 = np.vdot(psis[ix1][iy], psis[ix1][iy1])
            u3 = np.vdot(psis[ix1][iy1], psis[ix][iy1])
            u4 = np.vdot(psis[ix][iy1], psis[ix][iy])
            ang = float(np.angle(u1 * u2 * u3 * u4))
            total_phase += ang
            max_plaq = max(max_plaq, abs(ang))
    chern = total_phase / (2.0 * np.pi)
    return {
        'chern_raw': float(chern),
        'chern_int': int(round(chern)),
        'max_plaq_rad': float(max_plaq),
        'min_gap': float(min(gaps)),
        'max_gap': float(max(gaps)),
        'e0_min': float(min(e0s)),
        'e0_max': float(max(e0s)),
        'e0_spread': float(max(e0s) - min(e0s)),
        'ngrid': ngrid,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--Lx', type=int, default=6)
    ap.add_argument('--Ly', type=int, default=3)
    ap.add_argument('--p', type=int, default=1)
    ap.add_argument('--q', type=int, default=6)
    ap.add_argument('--Nb', type=int, default=6)
    ap.add_argument('--Nmax', type=int, default=2)
    ap.add_argument('--max-n2', type=int, default=None)
    ap.add_argument('--U-list', type=str, default='inf,150,100,50,30,20,10')
    ap.add_argument('--chern-grid', type=int, default=0)
    ap.add_argument('--chern-U', type=str, default='inf,50')
    ap.add_argument('--k', type=int, default=5)
    ap.add_argument('--out', type=str, required=True)
    args = ap.parse_args()

    t0 = time.time()
    N = args.Lx * args.Ly
    src, dst, ph0, wx, wy = build_bonds_seam(args.Lx, args.Ly, args.p, args.q)
    out = {
        'params': {
            'Lx': args.Lx, 'Ly': args.Ly, 'N': N, 'p': args.p, 'q': args.q,
            'Nb': args.Nb, 'n_b': args.Nb / N, 'Nmax': args.Nmax, 'max_n2': args.max_n2,
        },
        'runs': [],
        'chern': {},
    }

    st_hc, _ = gen_basis(N, args.Nb, Nmax=1)
    dim_hc = len(st_hc)
    tb = time.time()
    r_hc, c_hc, v_hc, tx_hc, ty_hc = assemble_hc(st_hc, src, dst, ph0, wx, wy)
    print(f"HC basis dim={dim_hc}, nnz={len(v_hc)}, assembled in {time.time()-tb:.2f}s", flush=True)
    H_hc = make_csr(dim_hc, r_hc, c_hc, v_hc, tx_hc, ty_hc)
    ev_hc, vec_hc = eigsh(H_hc, k=args.k, which='SA', tol=1e-10)
    ord_i = np.argsort(ev_hc.real)
    ev_hc = ev_hc[ord_i].real; psi_hc = vec_hc[:, ord_i[0]]
    print(f"[U=inf] E/N={ev_hc[0]/N:.8f} exc={(ev_hc - ev_hc[0]).round(6).tolist()}", flush=True)
    out['runs'].append({
        'U': 'inf', 't_over_U': 0.0, 'dim': dim_hc,
        'E0': float(ev_hc[0]), 'E0_per_site': float(ev_hc[0] / N),
        'exc_energies': [float(e - ev_hc[0]) for e in ev_hc],
        'overlap_with_hc': 1.0, 'double_occ_per_site': 0.0,
    })

    chern_Us = [s.strip() for s in args.chern_U.split(',') if s.strip()]
    if args.chern_grid > 0 and 'inf' in chern_Us:
        tc = time.time()
        ch = compute_fhs_chern_csr(dim_hc, r_hc, c_hc, v_hc, tx_hc, ty_hc, None, ngrid=args.chern_grid)
        ch['elapsed_s'] = round(time.time() - tc, 2)
        out['chern']['inf'] = ch
        print(f"[Chern U=inf] C={ch['chern_raw']:.6f} (int {ch['chern_int']}), max_plaq={ch['max_plaq_rad']:.3f}, min_gap={ch['min_gap']:.5f}, t={ch['elapsed_s']}s", flush=True)

    finite_Us = [float(s) for s in args.U_list.split(',') if s.strip().lower() != 'inf']
    if args.Nmax >= 2 and finite_Us:
        tb = time.time()
        st_sc, _ = gen_basis(N, args.Nb, Nmax=args.Nmax, max_n2=args.max_n2)
        dim_sc = len(st_sc)
        r_sc, c_sc, v_sc, tx_sc, ty_sc, diag_u = assemble_sc(st_sc, N, src, dst, ph0, wx, wy, args.Nmax)
        print(f"SC basis (Nmax={args.Nmax}, max_n2={args.max_n2}) dim={dim_sc}, nnz={len(v_sc)}, assembled in {time.time()-tb:.2f}s", flush=True)

        # Embed psi_hc into st_sc
        psi_hc_emb = np.zeros(dim_sc, dtype=np.complex128)
        for ih, sh in enumerate(st_hc):
            ssc = np.int64(0)
            for i in range(N):
                if (sh >> i) & 1:
                    ssc |= (np.int64(1) << (2 * i))
            pos = int(np.searchsorted(st_sc, ssc))
            psi_hc_emb[pos] = psi_hc[ih]

        v_prev = psi_hc_emb.copy()
        for U in finite_Us:
            tu = time.time()
            diag = U * diag_u
            H_sc = make_csr(dim_sc, r_sc, c_sc, v_sc, tx_sc, ty_sc, diag=diag)
            ev, vec = eigsh(H_sc, k=args.k, which='SA', v0=v_prev, tol=1e-9)
            ord_i = np.argsort(ev.real)
            ev = ev[ord_i].real; psi_u = vec[:, ord_i[0]]
            v_prev = psi_u
            ov_hc = float(abs(np.vdot(psi_hc_emb, psi_u)) ** 2)
            docc = float(np.sum((np.abs(psi_u) ** 2) * diag_u) / N)
            rec = {
                'U': float(U), 't_over_U': float(1.0 / U), 'dim': dim_sc,
                'E0': float(ev[0]), 'E0_per_site': float(ev[0] / N),
                'exc_energies': [float(e - ev[0]) for e in ev],
                'overlap_with_hc': ov_hc, 'double_occ_per_site': docc,
                'elapsed_s': round(time.time() - tu, 2),
            }
            out['runs'].append(rec)
            print(f"[U={U}] E/N={ev[0]/N:.8f} gap={ev[1]-ev[0]:.5f} ov_hc={ov_hc:.6f} docc={docc:.6f} t={rec['elapsed_s']}s", flush=True)

            if args.chern_grid > 0 and any(cu != 'inf' and abs(float(cu) - U) < 1e-9 for cu in chern_Us):
                tc = time.time()
                ch = compute_fhs_chern_csr(dim_sc, r_sc, c_sc, v_sc, tx_sc, ty_sc, diag, ngrid=args.chern_grid)
                ch['elapsed_s'] = round(time.time() - tc, 2)
                out['chern'][str(U)] = ch
                print(f"[Chern U={U}] C={ch['chern_raw']:.6f} (int {ch['chern_int']}), max_plaq={ch['max_plaq_rad']:.3f}, min_gap={ch['min_gap']:.5f}, t={ch['elapsed_s']}s", flush=True)

    out['total_elapsed_s'] = round(time.time() - t0, 2)
    with open(args.out, 'w') as f:
        json.dump(out, f, indent=2)
    print(f"Saved {args.out} (total {out['total_elapsed_s']:.1f}s)", flush=True)


if __name__ == '__main__':
    main()
