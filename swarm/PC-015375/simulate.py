#!/usr/bin/env python3
"""Exact & sparse-Chebyshev simulations for PC-015375:
Ordering of decoherent-history recoherence / branch saturation relative to
local thermalization in non-integrable 1D spin chains with growing L(t) = floor(t/dt).

Strictly single-threaded (set OMP/OPENBLAS/MKL/NUMEXPR_NUM_THREADS=1 before launch).
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

import argparse
import json
import time
import numpy as np
from scipy.linalg import eigh, svdvals
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigsh, eigs as sp_eigs
from scipy.special import jv
from scipy.stats import unitary_group

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
EPS_LIST = [0.1, 0.2, 0.3, 0.5, 0.7]
ETA_LIST = [0.99, 0.90, 0.50]


def save_json(name, obj):
    os.makedirs(DATA_DIR, exist_ok=True)
    path = os.path.join(DATA_DIR, name)
    with open(path, "w") as f:
        json.dump(obj, f, indent=2)
    print(f"[saved {path} ({os.path.getsize(path)} bytes)]", flush=True)


# ---------------------------------------------------------------------------
# Spin-chain Hamiltonians and projectors
# ---------------------------------------------------------------------------

def build_xxz_sparse(N, Sz2, Delta1=0.8, Delta2=0.5):
    """PBC NNN-XXZ chain in fixed 2*Sz = Sz2 sector:
    H = sum_{l=0}^{N-1} (s_x^l s_x^{l+1} + s_y^l s_y^{l+1}
                         + Delta1 s_z^l s_z^{l+1} + Delta2 s_z^l s_z^{l+2}).
    """
    assert (N + Sz2) % 2 == 0
    n_up = (N + Sz2) // 2
    # Bit b=0 means spin UP (s_z = +0.5); b=1 means spin DOWN (s_z = -0.5).
    basis = np.array([s for s in range(1 << N) if (N - s.bit_count()) == n_up], dtype=np.int64)
    D = len(basis)
    idx_map = {int(s): i for i, s in enumerate(basis)}
    rows, cols, vals = [], [], []
    imbal = np.zeros(D, dtype=np.float64)
    z0 = np.zeros(D, dtype=np.float64)
    for i in range(D):
        s = int(basis[i])
        diag = 0.0
        for l in range(N):
            zl = 0.5 - ((s >> l) & 1)
            l1 = (l + 1) % N
            l2 = (l + 2) % N
            zl1 = 0.5 - ((s >> l1) & 1)
            zl2 = 0.5 - ((s >> l2) & 1)
            diag += Delta1 * zl * zl1 + Delta2 * zl * zl2
            imbal[i] += zl if l < N // 2 else -zl
            if l == 0:
                z0[i] = 2.0 * zl
            if ((s >> l) & 1) != ((s >> l1) & 1):
                s2 = s ^ (1 << l) ^ (1 << l1)
                rows.append(i)
                cols.append(idx_map[s2])
                vals.append(0.5)
        rows.append(i)
        cols.append(i)
        vals.append(diag)
    H = csr_matrix((vals, (rows, cols)), shape=(D, D), dtype=np.float64)
    return H, basis, imbal, z0


def build_xxz_k_sector(N, Sz2, k_mom, Delta1=0.8, Delta2=0.5):
    """Translation-momentum sector k_mom of PBC NNN-XXZ for level-spacing check."""
    n_up = (N + Sz2) // 2
    mask = (1 << N) - 1

    def rot(s):
        return ((s << 1) | (s >> (N - 1))) & mask

    def rep_per(s):
        r = s
        cur = s
        for p in range(1, N + 1):
            cur = rot(cur)
            if cur < r:
                r = cur
            if cur == s:
                return r, p
        return r, N

    seen, reps, pers = {}, [], []
    for s in range(1 << N):
        if (N - s.bit_count()) != n_up:
            continue
        r, per = rep_per(s)
        if r == s and (k_mom * per) % N == 0:
            seen[r] = len(reps)
            reps.append(r)
            pers.append(per)
    D = len(reps)
    H = np.zeros((D, D), dtype=np.complex128)
    omega = np.exp(-1j * 2.0 * np.pi * k_mom / N)
    for i, s in enumerate(reps):
        diag = 0.0
        for l in range(N):
            zl = 0.5 - ((s >> l) & 1)
            l1 = (l + 1) % N
            l2 = (l + 2) % N
            diag += Delta1 * zl * (0.5 - ((s >> l1) & 1)) + Delta2 * zl * (0.5 - ((s >> l2) & 1))
            if ((s >> l) & 1) != ((s >> l1) & 1):
                s2 = s ^ (1 << l) ^ (1 << l1)
                cur, best, m_best = s2, s2, 0
                for m in range(1, N):
                    cur = rot(cur)
                    if cur < best:
                        best, m_best = cur, m
                if best in seen:
                    j = seen[best]
                    H[j, i] += 0.5 * np.sqrt(pers[i] / pers[j]) * (omega ** (-m_best))
        H[i, i] += diag
    assert np.max(np.abs(H - H.conj().T)) < 1e-12
    return H


def build_tilted_ising_sparse(N, J=1.0, hx=-1.05, hz=0.5, hz0=0.15):
    """OBC tilted-field Ising chain with symmetry-breaking boundary field hz0 on site 0:
    H = sum_{j=0}^{N-2} J Z_j Z_{j+1} + sum_{j=0}^{N-1} (hx X_j + hz Z_j) + hz0 Z_0.
    """
    D = 1 << N
    idx = np.arange(D, dtype=np.int64)
    diag = np.zeros(D, dtype=np.float64)
    for j in range(N):
        zj = 1.0 - 2.0 * ((idx >> j) & 1)
        diag += (hz + (hz0 if j == 0 else 0.0)) * zj
        if j < N - 1:
            zj1 = 1.0 - 2.0 * ((idx >> (j + 1)) & 1)
            diag += J * zj * zj1
    rows_list = [idx]
    cols_list = [idx]
    vals_list = [diag]
    for j in range(N):
        rows_list.append(idx)
        cols_list.append(idx ^ (1 << j))
        vals_list.append(np.full(D, hx, dtype=np.float64))
    H = csr_matrix(
        (np.concatenate(vals_list), (np.concatenate(rows_list), np.concatenate(cols_list))),
        shape=(D, D),
        dtype=np.float64,
    )
    return H


def build_ising_half_energy_basis(N, J=1.0, hx=-1.05, hz=0.5, hz0=0.15):
    """Eigenbasis VB of B0 = H_L - H_R for OBC tilted-field Ising (bit 0..h-1 is L)."""
    h = N // 2
    HL = build_tilted_ising_sparse(h, J=J, hx=hx, hz=hz, hz0=hz0).toarray()
    HR = build_tilted_ising_sparse(N - h, J=J, hx=hx, hz=hz, hz0=0.0).toarray()
    eL, vL = eigh(HL)
    eR, vR = eigh(HR)
    diff = eL[:, None] - eR[None, :]  # (2^h, 2^(N-h))
    mask0 = diff.T.ravel() > 0  # index iL + 2^h * iR
    VB = np.kron(vR, vL)
    return VB, mask0, diff.T.ravel()


def r_ratio(evals):
    s = np.diff(np.sort(evals))
    s = s[s > 1e-12]
    rs = np.minimum(s[:-1], s[1:]) / np.maximum(s[:-1], s[1:])
    return float(np.mean(rs))


# ---------------------------------------------------------------------------
# Propagators (exact ED and sparse Chebyshev)
# ---------------------------------------------------------------------------

def make_ed_propagator(evals, evecs, dt):
    phases = np.exp(-1j * evals * dt)

    def apply_U(V):
        if V.ndim == 1:
            return evecs @ ((evecs.T @ V) * phases)
        return evecs @ ((evecs.T @ V) * phases[:, None])

    return apply_U


def make_cheb_propagator(H_csr, dt, bounds=None, tol=1e-13):
    if bounds is None:
        emin = float(eigsh(H_csr, k=1, which="SA", return_eigenvectors=False)[0])
        emax = float(eigsh(H_csr, k=1, which="LA", return_eigenvectors=False)[0])
        bounds = (emin, emax)
    emin, emax = bounds
    pad = 0.05 * (emax - emin)
    a = 0.5 * (emax - emin) + pad
    b = 0.5 * (emax + emin)
    x = a * abs(dt)
    K = int(np.ceil(x + 30))
    while abs(jv(K, x)) > tol or K < x + 10:
        K += 10
    coeffs = np.array([jv(k, x) * ((-1j) ** k) for k in range(K + 1)], dtype=np.complex128)
    coeffs[1:] *= 2.0
    if dt < 0:
        coeffs = coeffs.conj()
    phase_b = np.exp(-1j * b * dt)

    def apply_U(V):
        T0 = V.astype(np.complex128, copy=True)
        out = coeffs[0] * T0
        T1 = (H_csr @ T0 - b * T0) / a
        out += coeffs[1] * T1
        for k in range(2, K + 1):
            T2 = 2.0 * ((H_csr @ T1 - b * T1) / a) - T0
            out += coeffs[k] * T2
            T0, T1 = T1, T2
        return out * phase_b

    return apply_U, bounds, K


# ---------------------------------------------------------------------------
# Thermalization & entanglement diagnostics
# ---------------------------------------------------------------------------

def half_chain_entropy_vec(psi, basis=None, N=None, is_full_basis=False):
    """Exact bipartite von Neumann entanglement entropy (in nats) across N/2 cut."""
    h = N // 2
    dL = 1 << h
    dR = 1 << (N - h)
    if is_full_basis:
        mat = psi.reshape(dR, dL)  # bit 0..h-1 is L (fast), bit h..N-1 is R (slow)
    else:
        mat = np.zeros((dR, dL), dtype=np.complex128)
        iL = basis & (dL - 1)
        iR = basis >> h
        mat[iR, iL] = psi
    sv = svdvals(mat)
    p = sv * sv
    p = p[p > 1e-30]
    return float(-np.sum(p * np.log(p)))


def measure_thermalization_ed(evals, evecs, H_mat, mask0, psi0, basis=None, N=None,
                              is_full_basis=False, z0_diag=None, tmax=80.0, dt_grid=0.25):
    i0 = np.where(mask0)[0]
    c0 = evecs.T @ psi0
    p0_E = np.sum(evecs[i0, :] ** 2, axis=0)
    p_diag = float(np.sum(np.abs(c0) ** 2 * p0_E))
    ipr = float(np.sum(np.abs(c0) ** 4))
    E_mean = float(np.sum(np.abs(c0) ** 2 * evals))
    E_std = float(np.sqrt(max(0.0, float(np.sum(np.abs(c0) ** 2 * (evals - E_mean) ** 2)))))
    ts = np.arange(0.0, tmax + 1e-9, dt_grid)
    pt = np.zeros(len(ts), dtype=np.float64)
    z0t = np.zeros(len(ts), dtype=np.float64) if z0_diag is not None else None
    # Sample entanglement on coarser grid to keep fast
    s_stride = max(1, int(round(0.5 / dt_grid)))
    s_ts, s_vals = [], []
    for i, t in enumerate(ts):
        psi = evecs @ (c0 * np.exp(-1j * evals * t))
        pt[i] = float(np.sum(np.abs(psi[i0]) ** 2))
        if z0_diag is not None:
            z0t[i] = float(np.sum(np.abs(psi) ** 2 * z0_diag))
        if i % s_stride == 0 and N is not None and t <= 30.0:
            s_ts.append(float(t))
            s_vals.append(half_chain_entropy_vec(psi, basis=basis, N=N, is_full_basis=is_full_basis))
    return _summarize_therm(ts, pt, p_diag, E_mean, E_std, 1.0 / ipr,
                            s_ts, s_vals, z0t, p_eq=float(mask0.mean()))


def measure_thermalization_cheb(H_csr, bounds, mask0, psi0, basis=None, N=None,
                                is_full_basis=False, z0_diag=None, tmax=120.0, dt_grid=0.5):
    apply_dt, _, _ = make_cheb_propagator(H_csr, dt_grid, bounds=bounds)
    psi = psi0.astype(np.complex128, copy=True)
    nsteps = int(round(tmax / dt_grid))
    ts = np.arange(nsteps + 1, dtype=np.float64) * dt_grid
    pt = np.zeros(nsteps + 1, dtype=np.float64)
    z0t = np.zeros(nsteps + 1, dtype=np.float64) if z0_diag is not None else None
    s_ts, s_vals = [], []
    Hpsi = H_csr @ psi0
    E_mean = float(np.vdot(psi0, Hpsi).real)
    E_std = float(np.sqrt(max(0.0, float(np.vdot(Hpsi, Hpsi).real) - E_mean ** 2)))
    for i in range(nsteps + 1):
        pt[i] = float(np.sum(np.abs(psi[mask0]) ** 2))
        if z0_diag is not None:
            z0t[i] = float(np.sum(np.abs(psi) ** 2 * z0_diag))
        if N is not None and ts[i] <= 30.0 and i % 2 == 0:
            s_ts.append(float(ts[i]))
            s_vals.append(half_chain_entropy_vec(psi, basis=basis, N=N, is_full_basis=is_full_basis))
        if i < nsteps:
            psi = apply_dt(psi)
    # Estimate p_diag as late-time average over second half of trajectory
    p_diag = float(np.mean(pt[len(pt) // 2:]))
    p_late_std = float(np.std(pt[len(pt) // 2:]))
    out = _summarize_therm(ts, pt, p_diag, E_mean, E_std, None, s_ts, s_vals, z0t,
                           p_eq=float(mask0.mean()))
    out["p_diag_is_time_avg"] = True
    out["p_late_std"] = p_late_std
    return out


def _summarize_therm(ts, pt, p_diag, E_mean, E_std, D_eff, s_ts, s_vals, z0t, p_eq):
    dev0 = abs(pt[0] - p_diag)
    res = {
        "p0": float(pt[0]),
        "p_diag": float(p_diag),
        "p_eq": float(p_eq),
        "E_mean": float(E_mean),
        "E_std": float(E_std),
        "D_eff": float(D_eff) if D_eff is not None else None,
        "p_late_fluct_max": float(np.max(np.abs(pt[len(pt) // 2:] - p_diag))),
    }
    for name, frac in [("1e", np.exp(-1.0)), ("01", 0.1), ("05", 0.05)]:
        if dev0 < 1e-6:
            res[f"t_{name}_first"] = 0.0
            res[f"t_{name}_last_exc"] = 0.0
        else:
            ii = np.where(np.abs(pt - p_diag) <= frac * dev0)[0]
            res[f"t_{name}_first"] = float(ts[ii[0]]) if len(ii) else None
            ex = np.where(np.abs(pt - p_diag) > frac * dev0)[0]
            res[f"t_{name}_last_exc"] = float(ts[ex[-1]]) if len(ex) else 0.0
    if s_vals:
        s_arr = np.array(s_vals)
        s_plat = float(np.mean(s_arr[len(s_arr) // 2:]))
        s_0 = float(s_arr[0])
        ii = np.where(s_arr >= s_0 + 0.9 * (s_plat - s_0))[0] if s_plat > s_0 + 1e-6 else [0]
        res["S_plat"] = s_plat
        res["t_S_09"] = float(s_ts[ii[0]]) if len(ii) else None
    if z0t is not None:
        z_diag = float(np.mean(z0t[len(z0t) // 2:]))
        zd0 = abs(z0t[0] - z_diag)
        if zd0 > 0.05:
            ii = np.where(np.abs(z0t - z_diag) <= np.exp(-1.0) * zd0)[0]
            res["t_z0_1e"] = float(ts[ii[0]]) if len(ii) else None
        else:
            res["t_z0_1e"] = None
    # Store subsampled curve (every ~1.0 time unit, max 60 pts) for figures
    stride = max(1, len(ts) // 60)
    res["ts_sub"] = [round(float(x), 3) for x in ts[::stride]]
    res["pt_sub"] = [round(float(x), 5) for x in pt[::stride]]
    return res


# ---------------------------------------------------------------------------
# Fine-grained histories, branch counts, (0^L, 0^{L-1}1), inhomogeneous
# ---------------------------------------------------------------------------

def greedy_indep_set_size(adj_bool):
    """Greedy minimum-degree independent set size on conflict graph (lower bound on alpha(G))."""
    m = adj_bool.shape[0]
    if m == 0:
        return 0
    deg = adj_bool.sum(axis=1).astype(np.int64)
    alive = np.ones(m, dtype=bool)
    count = 0
    # Iteratively pick alive vertex with smallest current degree in induced subgraph
    while True:
        cand = np.where(alive)[0]
        if len(cand) == 0:
            break
        v = cand[int(np.argmin(deg[cand]))]
        count += 1
        nbrs = np.where(alive & adj_bool[v])[0]
        alive[v] = False
        alive[nbrs] = False
        if len(nbrs) > 0:
            # Update degrees of remaining alive vertices by subtracting edges to {v} U nbrs
            rem = np.where(alive)[0]
            if len(rem) > 0:
                deg[rem] -= adj_bool[rem, v].astype(np.int64)
                deg[rem] -= adj_bool[np.ix_(rem, nbrs)].sum(axis=1)
    return int(count)


def compute_fine_histories(apply_U, mask0, psi0, dt, Lmax, q_null=1e-30, compute_greedy=True):
    """Exact fine-grained binary history NDF for L = 1..Lmax."""
    D = len(psi0)
    idx_m = [np.where(mask0)[0], np.where(~mask0)[0]]
    V = apply_U(psi0[:, None])
    hv = [V[idx_m[0], :], V[idx_m[1], :]]
    hb = [np.array([0], dtype=np.int64), np.array([1], dtype=np.int64)]

    rows = []
    for L in range(1, Lmax + 1):
        ws = [np.sum(np.abs(hv[b]) ** 2, axis=0) for b in [0, 1]]
        all_w = np.concatenate(ws)
        n0 = len(ws[0])
        total_w = float(np.sum(all_w))
        gmax_all = 0.0
        gmean_sum = 0.0
        npairs = 0
        best_info = None
        strict = {str(e): 0 for e in EPS_LIST}
        greedy = {str(e): 0 for e in EPS_LIST}
        G_blocks = []

        for b in [0, 1]:
            nz = ws[b] > q_null
            m = int(np.sum(nz))
            if m >= 2:
                Vnz = hv[b][:, nz] / np.sqrt(ws[b][nz])[None, :]
                Gb = np.abs(Vnz.conj().T @ Vnz)
                np.fill_diagonal(Gb, 0.0)
                rmax = np.max(Gb, axis=1)
                for e in EPS_LIST:
                    strict[str(e)] += int(np.sum(rmax <= e))
                    if compute_greedy and m <= 512:
                        greedy[str(e)] += greedy_indep_set_size(Gb > e)
                mx = float(np.max(rmax))
                if mx > gmax_all:
                    gmax_all = mx
                    flat = int(np.argmax(Gb))
                    ii, jj = divmod(flat, m)
                    nz_idx = np.where(nz)[0]
                    bx, by = int(hb[b][nz_idx[ii]]), int(hb[b][nz_idx[jj]])
                    diff_bits = [k + 1 for k in range(L) if ((bx ^ by) >> k) & 1]
                    best_info = {
                        "ham": len(diff_bits),
                        "diff_pos": diff_bits,
                        "x_bits": format(bx, f"0{L}b")[::-1],
                        "y_bits": format(by, f"0{L}b")[::-1],
                        "wx": float(ws[b][nz_idx[ii]]),
                        "wy": float(ws[b][nz_idx[jj]]),
                    }
                gmean_sum += float(np.sum(Gb))
                npairs += m * (m - 1)
                G_blocks.append((b, nz, Gb))
            else:
                for e in EPS_LIST:
                    strict[str(e)] += m
                    greedy[str(e)] += m
                G_blocks.append((b, nz, None))

        # Born-typical sets T_eta(L)
        order = np.argsort(all_w)[::-1]
        csum = np.cumsum(all_w[order])
        typ = {}
        for eta in ETA_LIST:
            k = int(np.searchsorted(csum, eta)) + 1
            k = min(k, len(all_w))
            sel = np.zeros(len(all_w), dtype=bool)
            sel[order[:k]] = True
            sb_l = [sel[:n0], sel[n0:]]
            gt = 0.0
            for b, nz, Gb in G_blocks:
                if Gb is not None:
                    sb = sb_l[b][nz]
                    if int(np.sum(sb)) >= 2:
                        gt = max(gt, float(np.max(Gb[np.ix_(sb, sb)])))
            typ[str(eta)] = {
                "k": int(k),
                "gmax": gt,
                "w_thresh": float(all_w[order[k - 1]]),
            }

        # Weight of 0^L and 1^L explicitly
        w_0L = float(ws[0][0])  # hb[0][0] == 0
        w_1L = float(ws[1][-1])  # hb[1][-1] == 2^L - 1
        # Check whether 0^L is inside T_0.90
        w_thresh_90 = typ["0.9"]["w_thresh"]
        # Overlap (0^L, 0^{L-1}1)
        ov_0L = 0.0
        if L >= 2 and ws[0][0] > q_null and ws[0][1] > q_null:
            ov_0L = float(abs(np.vdot(hv[0][:, 0], hv[0][:, 1])) / np.sqrt(ws[0][0] * ws[0][1]))

        rows.append({
            "L": L,
            "t": float(L * dt),
            "total_w": total_w,
            "n_hist": int(len(all_w)),
            "n_nz": int(np.sum(all_w > q_null)),
            "w_min": float(np.min(all_w)),
            "w_max": float(np.max(all_w)),
            "w_0L": w_0L,
            "w_1L": w_1L,
            "zeroL_in_typ90": bool(w_0L >= w_thresh_90),
            "ov_0L_pair": ov_0L,
            "gmax_all": gmax_all,
            "gmean": gmean_sum / npairs if npairs > 0 else 0.0,
            "typ": typ,
            "strict": strict,
            "greedy": greedy if (compute_greedy and max(len(ws[0]), len(ws[1])) <= 512) else None,
            "best_pair": best_info,
        })

        if L < Lmax:
            Vfull = np.zeros((D, len(all_w)), dtype=np.complex128)
            Vfull[idx_m[0], :n0] = hv[0]
            Vfull[idx_m[1], n0:] = hv[1]
            Vn = apply_U(Vfull)
            hv = [Vn[idx_m[0], :], Vn[idx_m[1], :]]
            ab = np.concatenate(hb)
            hb = [ab | (0 << L), ab | (1 << L)]
    return rows


def track_extreme_pairs(apply_U, mask0, psi0, dt, Lmax=80):
    """Track (0^L, 0^{L-1}1) and (1^L, 1^{L-1}0) exactly up to Lmax."""
    m0 = mask0
    m1 = ~mask0
    v1 = apply_U(psi0)
    vx0 = v1 * m0
    vy0 = v1 * m1
    vx1 = v1 * m1
    vy1 = v1 * m0
    # Renormalize periodically to prevent float64 underflow while keeping exact log10 weight!
    logw_x0 = 0.0
    logw_y0 = 0.0
    logw_x1 = 0.0
    logw_y1 = 0.0

    def step_norm(vec, logw):
        nrm = float(np.linalg.norm(vec))
        if nrm > 0.0:
            return vec / nrm, logw + 2.0 * np.log10(nrm)
        return vec, -np.inf

    vx0, logw_x0 = step_norm(vx0, logw_x0)
    vy0, logw_y0 = step_norm(vy0, logw_y0)
    vx1, logw_x1 = step_norm(vx1, logw_x1)
    vy1, logw_y1 = step_norm(vy1, logw_y1)

    rows = []
    for L in range(2, Lmax + 1):
        vx0, logw_x0 = step_norm(apply_U(vx0) * m0, logw_x0)
        vy0, logw_y0 = step_norm(apply_U(vy0) * m0, logw_y0)
        vx1, logw_x1 = step_norm(apply_U(vx1) * m1, logw_x1)
        vy1, logw_y1 = step_norm(apply_U(vy1) * m1, logw_y1)
        ov0 = float(abs(np.vdot(vx0, vy0))) if (logw_x0 > -200 and logw_y0 > -200) else None
        ov1 = float(abs(np.vdot(vx1, vy1))) if (logw_x1 > -200 and logw_y1 > -200) else None
        rows.append({
            "L": L,
            "t": float(L * dt),
            "ov_0": ov0,
            "ov_1": ov1,
            "log10_w0L": float(logw_x0),
            "log10_2L_w0L": float(logw_x0 + L * np.log10(2.0)),
            "log10_w1L": float(logw_x1),
            "log10_2L_w1L": float(logw_x1 + L * np.log10(2.0)),
        })
    cross_0 = {str(e): next((r["L"] for r in rows if r["ov_0"] is not None and r["ov_0"] > e), None)
               for e in EPS_LIST}
    cross_1 = {str(e): next((r["L"] for r in rows if r["ov_1"] is not None and r["ov_1"] > e), None)
               for e in EPS_LIST}
    return {"cross_0": cross_0, "cross_1": cross_1, "series": rows}


def compute_inhomogeneous_histories(apply_U, mask0, psi0, dt, Lmax=120):
    """Exact inhomogeneous frequency histories |psi'(n; L)> for L = 1..Lmax in O(L^2) matvecs."""
    D = len(psi0)
    i0 = np.where(mask0)[0]
    i1 = np.where(~mask0)[0]
    V = apply_U(psi0)
    p0 = np.zeros((D, 2), dtype=np.complex128)
    p1 = np.zeros((D, 2), dtype=np.complex128)
    p0[i0, 0] = V[i0]
    p1[i1, 1] = V[i1]
    checkpoints = sorted(set([2, 3, 4, 5, 6, 8, 10, 12, 15, 18, 20, 25, 30, 40, 50, 60, 80, 100, 120]))
    cross_all = {str(e): None for e in EPS_LIST}
    cross_99 = {str(e): None for e in EPS_LIST}
    cross_90 = {str(e): None for e in EPS_LIST}
    snaps = []
    for L in range(1, Lmax + 1):
        w = np.sum(np.abs(p0) ** 2, axis=0) + np.sum(np.abs(p1) ** 2, axis=0)
        nz = w > 1e-30
        if int(np.sum(nz)) >= 2:
            p0n = p0[:, nz] / np.sqrt(w[nz])[None, :]
            p1n = p1[:, nz] / np.sqrt(w[nz])[None, :]
            G = np.abs(p0n.conj().T @ p0n + p1n.conj().T @ p1n)
            np.fill_diagonal(G, 0.0)
            g_all = float(np.max(G))
            wnz = w[nz]
            ord_ = np.argsort(wnz)[::-1]
            cs = np.cumsum(wnz[ord_])
            g_typ = {}
            for eta in [0.99, 0.90]:
                k = min(int(np.searchsorted(cs, eta)) + 1, len(ord_))
                sel = ord_[:k]
                g_typ[eta] = float(np.max(G[np.ix_(sel, sel)])) if k >= 2 else 0.0
            for e in EPS_LIST:
                se = str(e)
                if cross_all[se] is None and g_all > e:
                    cross_all[se] = L
                if cross_99[se] is None and g_typ[0.99] > e:
                    cross_99[se] = L
                if cross_90[se] is None and g_typ[0.90] > e:
                    cross_90[se] = L
        else:
            g_all = 0.0
            g_typ = {0.99: 0.0, 0.90: 0.0}
        if L in checkpoints or L == Lmax:
            snaps.append({
                "L": L,
                "t": float(L * dt),
                "gmax_all": g_all,
                "gmax_typ99": g_typ[0.99],
                "gmax_typ90": g_typ[0.90],
                "n_nz": int(np.sum(nz)),
            })
        if L < Lmax:
            Psi = p0 + p1
            UPsi = apply_U(Psi)
            p0n_ = np.zeros((D, L + 2), dtype=np.complex128)
            p1n_ = np.zeros((D, L + 2), dtype=np.complex128)
            p0n_[i0, :L + 1] = UPsi[i0, :]
            p1n_[i1, 1:L + 2] = UPsi[i1, :]
            p0, p1 = p0n_, p1n_
    return {"cross_all": cross_all, "cross_99": cross_99, "cross_90": cross_90, "snaps": snaps}


def t0_spectral_info(evals, evecs, H_mat, mask0, dt, obs_diag=None):
    i0 = np.where(mask0)[0]
    D0 = len(i0)
    U = (evecs * np.exp(-1j * evals * dt)[None, :]) @ evecs.T
    T0 = U[np.ix_(i0, i0)]
    if D0 <= 450:
        w, v = np.linalg.eig(T0)
        ord_ = np.argsort(np.abs(w))[::-1]
        w = w[ord_[:5]]
        v = v[:, ord_[:5]]
    else:
        w, v = sp_eigs(T0, k=5, which="LM")
        ord_ = np.argsort(np.abs(w))[::-1]
        w = w[ord_]
        v = v[:, ord_]
    vf = np.zeros(len(evals), dtype=np.complex128)
    vf[i0] = v[:, 0]
    E0 = float(np.vdot(vf, H_mat @ vf).real)
    ipr0 = float(np.sum(np.abs(v[:, 0]) ** 4))
    obs0 = float(np.sum(np.abs(v[:, 0]) ** 2 * obs_diag[i0])) if obs_diag is not None else None
    # Also Petz purity of T0^k at k=5,10,15,20,30
    M = np.eye(D0, dtype=np.complex128)
    pk = {}
    for k in range(1, 31):
        M = T0 @ M
        M /= np.linalg.norm(M, "fro")
        if k in [5, 10, 15, 20, 30]:
            G = M.conj().T @ M
            pk[str(k)] = float(np.sum(np.abs(G) ** 2) / (np.trace(G).real ** 2))
    return {
        "D0": int(D0),
        "top5_abs_lam": [float(abs(x)) for x in w],
        "lam1_over_lam0": float(abs(w[1]) / abs(w[0])) if len(w) > 1 else 0.0,
        "E_top": E0,
        "inv_IPR_top": float(1.0 / ipr0),
        "obs_top": obs0,
        "P_T0k": pk,
        "T0_sym_err": float(np.max(np.abs(T0 - T0.T))),
    }


def extract_crossings(rows, key="all"):
    out = {}
    for e in EPS_LIST:
        se = str(e)
        if key == "all":
            val = next((r["L"] for r in rows if r["gmax_all"] > e), None)
        else:
            val = next((r["L"] for r in rows if r["typ"][key]["gmax"] > e), None)
        out[se] = val
    return out


# ---------------------------------------------------------------------------
# Suites
# ---------------------------------------------------------------------------

def suite_chaos():
    res = {}
    for d1, d2 in [(0.8, 0.5), (1.5, 0.5), (1.5, 0.0)]:
        H = build_xxz_k_sector(14, 2, 1, d1, d2)
        ev = eigh(H, eigvals_only=True)
        mid = ev[len(ev) // 4: 3 * len(ev) // 4]
        res[f"XXZ_N14_Sz2_2_k1_({d1},{d2})"] = {"dim": int(len(ev)), "r_bulk": r_ratio(mid)}
    for hz0 in [0.05, 0.15]:
        for N in [8, 10]:
            H = build_tilted_ising_sparse(N, J=1.0, hx=-1.05, hz=0.5, hz0=hz0).toarray()
            ev = eigh(H, eigvals_only=True)
            mid = ev[len(ev) // 4: 3 * len(ev) // 4]
            res[f"Ising_OBC_N{N}_hz0_{hz0}"] = {"dim": int(len(ev)), "r_bulk": r_ratio(mid)}
    save_json("chaos_checks.json", res)


def pick_xxz_states(H_csr, mask0, imbal, seed=42):
    D = len(imbal)
    Ed = H_csr.diagonal()
    # 1. Domain wall (maximum imbalance product state)
    dw_i = int(np.argmax(imbal))
    psi_dw = np.zeros(D, dtype=np.complex128)
    psi_dw[dw_i] = 1.0
    # 2. Mid-energy low-entropy product state with large imbalance (|E| small, imb >= 2)
    cands = np.where(mask0 & (np.abs(Ed) <= 0.6) & (imbal >= 1.5))[0]
    if len(cands) == 0:
        cands = np.where(mask0 & (np.abs(Ed) <= 1.0))[0]
    mid_i = int(cands[np.argmin(np.abs(Ed[cands]))])
    psi_mid = np.zeros(D, dtype=np.complex128)
    psi_mid[mid_i] = 1.0
    # 3. Haar+ in H_0
    rng = np.random.default_rng(seed)
    i0 = np.where(mask0)[0]
    psi_h = np.zeros(D, dtype=np.complex128)
    v = rng.standard_normal(len(i0)) + 1j * rng.standard_normal(len(i0))
    psi_h[i0] = v / np.linalg.norm(v)
    return {
        "DW": (psi_dw, {"basis_idx": dw_i, "E_diag": float(Ed[dw_i]), "imbal": float(imbal[dw_i])}),
        "MidE": (psi_mid, {"basis_idx": mid_i, "E_diag": float(Ed[mid_i]), "imbal": float(imbal[mid_i])}),
        "Haar+": (psi_h, {"seed": seed}),
    }


def suite_xxz_scaling():
    results = {"model": "NNN-XXZ PBC (Delta1=0.8, Delta2=0.5), Pi_0={Sz_L - Sz_R > 0}", "sizes": {}}
    # Exact ED sizes: N = 6, 8, 10, 12, 14
    ed_specs = [(6, 0, 11), (8, 2, 11), (10, 0, 10), (12, 2, 10), (14, 0, 9)]
    dt_list = [1.0, 2.0, 5.0, 10.0, 20.0]

    for N, Sz2, Lmax in ed_specs:
        t0 = time.time()
        H_csr, basis, imbal, z0 = build_xxz_sparse(N, Sz2, 0.8, 0.5)
        H_mat = H_csr.toarray()
        evals, evecs = eigh(H_mat)
        D = len(basis)
        mask0 = imbal > 0
        assert int(mask0.sum()) * 2 == D, "Expected balanced D0=D1=D/2"
        states = pick_xxz_states(H_csr, mask0, imbal, seed=42)
        entry = {
            "N": N, "Sz2": Sz2, "D": D, "D0": int(mask0.sum()), "method": "ED",
            "E_min": float(evals[0]), "E_max": float(evals[-1]),
            "states": {}, "T0_modes": {},
        }
        # T0 spectral modes
        for dt in [2.0, 5.0, 10.0, 20.0]:
            entry["T0_modes"][str(dt)] = t0_spectral_info(evals, evecs, H_mat, mask0, dt, obs_diag=imbal)
        # States
        for sname, (psi0, meta) in states.items():
            th = measure_thermalization_ed(evals, evecs, H_mat, mask0, psi0, basis=basis, N=N,
                                           z0_diag=z0, tmax=80.0, dt_grid=0.25)
            s_entry = {"meta": meta, "therm": th, "by_dt": {}, "extreme": {}, "inhom": {}}
            for dt in dt_list:
                apply_U = make_ed_propagator(evals, evecs, dt)
                rows = compute_fine_histories(apply_U, mask0, psi0, dt, Lmax, compute_greedy=(Lmax <= 10 or N <= 10))
                s_entry["by_dt"][str(dt)] = {
                    "cross_all": extract_crossings(rows, "all"),
                    "cross_99": extract_crossings(rows, "0.99"),
                    "cross_90": extract_crossings(rows, "0.9"),
                    "cross_50": extract_crossings(rows, "0.5"),
                    "rows": rows,
                }
                if dt in [2.0, 5.0, 20.0]:
                    s_entry["extreme"][str(dt)] = track_extreme_pairs(apply_U, mask0, psi0, dt, Lmax=80)
                if dt in [5.0, 20.0] and N <= 14:
                    s_entry["inhom"][str(dt)] = compute_inhomogeneous_histories(apply_U, mask0, psi0, dt, Lmax=120)
            entry["states"][sname] = s_entry

        # Haar+ 5-seed robustness for N <= 12
        if N <= 12:
            haar_ens = {}
            for dt in [5.0, 20.0]:
                apply_U = make_ed_propagator(evals, evecs, dt)
                gmax_seeds = []
                cross_seeds = {str(e): [] for e in EPS_LIST}
                for sd in [42, 43, 44, 45, 46]:
                    rng = np.random.default_rng(sd)
                    i0 = np.where(mask0)[0]
                    ph = np.zeros(D, dtype=np.complex128)
                    v = rng.standard_normal(len(i0)) + 1j * rng.standard_normal(len(i0))
                    ph[i0] = v / np.linalg.norm(v)
                    rs = compute_fine_histories(apply_U, mask0, ph, dt, min(Lmax, 9), compute_greedy=False)
                    gmax_seeds.append([r["gmax_all"] for r in rs])
                    cr = extract_crossings(rs, "all")
                    for e in EPS_LIST:
                        cross_seeds[str(e)].append(cr[str(e)])
                arr = np.array(gmax_seeds)
                haar_ens[str(dt)] = {
                    "mean_gmax": [float(x) for x in arr.mean(axis=0)],
                    "std_gmax": [float(x) for x in arr.std(axis=0)],
                    "cross_all_seeds": cross_seeds,
                }
            entry["haar_5seed"] = haar_ens

        # q_null convergence check at N=12, dt=5.0, DW
        if N == 12:
            apply_U = make_ed_propagator(evals, evecs, 5.0)
            qconv = {}
            for qn in [1e-30, 1e-20, 1e-12]:
                rs = compute_fine_histories(apply_U, mask0, states["DW"][0], 5.0, 9, q_null=qn, compute_greedy=False)
                qconv[f"{qn:.0e}"] = [r["gmax_all"] for r in rs]
            entry["q_null_conv_DW_dt5"] = qconv

        results["sizes"][str(N)] = entry
        print(f"[XXZ ED N={N} done in {time.time() - t0:.1f}s]", flush=True)

    # Sparse Chebyshev beyond ED: N = 16 (Sz2=2, D=11440) and N = 18 (Sz2=0, D=48620)
    for N, Sz2, Lmax, do_fine, do_inhom, dts_run in [
        (16, 2, 8, True, True, [2.0, 5.0, 20.0]),
        (18, 0, 0, False, False, [5.0, 20.0]),
    ]:
        t0 = time.time()
        H_csr, basis, imbal, z0 = build_xxz_sparse(N, Sz2, 0.8, 0.5)
        D = len(basis)
        mask0 = imbal > 0
        emin = float(eigsh(H_csr, k=1, which="SA", return_eigenvectors=False)[0])
        emax = float(eigsh(H_csr, k=1, which="LA", return_eigenvectors=False)[0])
        bounds = (emin, emax)
        states = pick_xxz_states(H_csr, mask0, imbal, seed=42)
        entry = {
            "N": N, "Sz2": Sz2, "D": D, "D0": int(mask0.sum()), "method": "Chebyshev",
            "E_min": emin, "E_max": emax, "states": {},
        }
        props = {}
        for dt in dts_run:
            ap, _, K = make_cheb_propagator(H_csr, dt, bounds=bounds)
            props[dt] = (ap, K)
        # Verify Chebyshev norm/unitarity on one vector
        for sname, (psi0, meta) in states.items():
            th = measure_thermalization_cheb(H_csr, bounds, mask0, psi0, basis=basis, N=N,
                                             z0_diag=z0, tmax=80.0 if N == 16 else 100.0, dt_grid=0.5)
            s_entry = {"meta": meta, "therm": th, "by_dt": {}, "extreme": {}, "inhom": {}}
            for dt in dts_run:
                ap, K = props[dt]
                if do_fine:
                    rows = compute_fine_histories(ap, mask0, psi0, dt, Lmax, compute_greedy=False)
                    s_entry["by_dt"][str(dt)] = {
                        "cheb_K": K,
                        "cross_all": extract_crossings(rows, "all"),
                        "cross_99": extract_crossings(rows, "0.99"),
                        "cross_90": extract_crossings(rows, "0.9"),
                        "cross_50": extract_crossings(rows, "0.5"),
                        "rows": rows,
                    }
                s_entry["extreme"][str(dt)] = track_extreme_pairs(ap, mask0, psi0, dt, Lmax=80 if N == 16 else 60)
                if do_inhom and dt in [5.0, 20.0]:
                    s_entry["inhom"][str(dt)] = compute_inhomogeneous_histories(ap, mask0, psi0, dt, Lmax=80)
            entry["states"][sname] = s_entry
        results["sizes"][str(N)] = entry
        print(f"[XXZ Cheb N={N} (D={D}) done in {time.time() - t0:.1f}s]", flush=True)

    # Also verify Cheb vs ED at N=12 explicitly
    H12, _, imbal12, _ = build_xxz_sparse(12, 2, 0.8, 0.5)
    ev12, evec12 = eigh(H12.toarray())
    p0 = np.zeros(len(imbal12), dtype=np.complex128); p0[int(np.argmax(imbal12))] = 1.0
    ap_ed = make_ed_propagator(ev12, evec12, 20.0)
    ap_ch, _, K20 = make_cheb_propagator(H12, 20.0)
    err_u = float(np.max(np.abs(ap_ed(p0) - ap_ch(p0))))
    r_ed = compute_fine_histories(ap_ed, imbal12 > 0, p0, 20.0, 6, compute_greedy=False)
    r_ch = compute_fine_histories(ap_ch, imbal12 > 0, p0, 20.0, 6, compute_greedy=False)
    err_g = max(abs(a["gmax_all"] - b["gmax_all"]) for a, b in zip(r_ed, r_ch))
    results["cheb_vs_ed_N12_dt20"] = {"K": K20, "max_state_err": err_u, "max_gmax_err": float(err_g)}
    print(f"[Cheb vs ED N=12 dt=20: state_err={err_u:.2e}, gmax_err={err_g:.2e}]", flush=True)

    save_json("xxz_scaling.json", results)


def suite_xxz_controls():
    results = {}
    # 1. Wang-Strasberg exact parameters (Delta1=1.5, Delta2=0.5) & integrable (1.5, 0.0)
    for label, d1, d2, sizes in [
        ("chaotic_1.5_0.5", 1.5, 0.5, [(8, 2, 10), (10, 0, 9), (12, 2, 9), (14, 0, 8)]),
        ("integrable_1.5_0.0", 1.5, 0.0, [(8, 2, 10), (10, 0, 9), (12, 2, 9)]),
    ]:
        blk = {}
        for N, Sz2, Lmax in sizes:
            t0 = time.time()
            H_csr, basis, imbal, z0 = build_xxz_sparse(N, Sz2, d1, d2)
            H_mat = H_csr.toarray()
            evals, evecs = eigh(H_mat)
            mask0 = imbal > 0
            states = pick_xxz_states(H_csr, mask0, imbal, seed=42)
            s_out = {}
            for sname, (psi0, meta) in states.items():
                th = measure_thermalization_ed(evals, evecs, H_mat, mask0, psi0, tmax=100.0, dt_grid=0.5)
                by_dt = {}
                ext = {}
                for dt in [5.0, 20.0]:
                    ap = make_ed_propagator(evals, evecs, dt)
                    rows = compute_fine_histories(ap, mask0, psi0, dt, Lmax, compute_greedy=False)
                    by_dt[str(dt)] = {
                        "cross_all": extract_crossings(rows, "all"),
                        "cross_90": extract_crossings(rows, "0.9"),
                        "gmax_all": [r["gmax_all"] for r in rows],
                        "gmax_typ90": [r["typ"]["0.9"]["gmax"] for r in rows],
                        "gmean": [r["gmean"] for r in rows],
                    }
                    ext[str(dt)] = track_extreme_pairs(ap, mask0, psi0, dt, Lmax=60)
                    del ext[str(dt)]["series"]  # keep compact
                s_out[sname] = {"meta": meta, "therm": {k: v for k, v in th.items() if not k.endswith("_sub")},
                                "by_dt": by_dt, "extreme": ext}
            blk[str(N)] = {"D": len(basis), "D0": int(mask0.sum()), "states": s_out,
                           "T0_20": t0_spectral_info(evals, evecs, H_mat, mask0, 20.0, obs_diag=imbal)}
            print(f"[XXZ ctrl {label} N={N} done in {time.time() - t0:.1f}s]", flush=True)
        results[label] = blk

    # 2. Biased projector: Pi_0 = {Sz_L - Sz_R > 1} (separates Born-typical vs all!)
    biased = {}
    for N, Sz2, Lmax in [(10, 0, 10), (12, 2, 10), (14, 0, 9)]:
        H_csr, basis, imbal, _ = build_xxz_sparse(N, Sz2, 0.8, 0.5)
        H_mat = H_csr.toarray()
        evals, evecs = eigh(H_mat)
        mask0 = imbal > 1.0  # minority subspace!
        D = len(basis)
        rng = np.random.default_rng(42)
        psi_h = np.zeros(D, dtype=np.complex128)
        v = rng.standard_normal(D) + 1j * rng.standard_normal(D)
        psi_h = v / np.linalg.norm(v)
        b_out = {"D": D, "D0": int(mask0.sum()), "p0_eq": float(mask0.mean()), "by_dt": {}, "inhom": {}}
        for dt in [5.0, 20.0]:
            ap = make_ed_propagator(evals, evecs, dt)
            rows = compute_fine_histories(ap, mask0, psi_h, dt, Lmax, compute_greedy=False)
            b_out["by_dt"][str(dt)] = {
                "cross_all": extract_crossings(rows, "all"),
                "cross_99": extract_crossings(rows, "0.99"),
                "cross_90": extract_crossings(rows, "0.9"),
                "cross_50": extract_crossings(rows, "0.5"),
                "rows_summary": [
                    {"L": r["L"], "gmax_all": r["gmax_all"], "gmax_99": r["typ"]["0.99"]["gmax"],
                     "gmax_90": r["typ"]["0.9"]["gmax"], "gmax_50": r["typ"]["0.5"]["gmax"],
                     "k90": r["typ"]["0.9"]["k"], "n_hist": r["n_hist"],
                     "best_ham": r["best_pair"]["ham"] if r["best_pair"] else None,
                     "best_x": r["best_pair"]["x_bits"] if r["best_pair"] else None}
                    for r in rows
                ],
            }
            if N <= 12:
                inh = compute_inhomogeneous_histories(ap, mask0, psi_h, dt, Lmax=120)
                b_out["inhom"][str(dt)] = inh
        biased[str(N)] = b_out
        print(f"[XXZ biased N={N} (D0/D={mask0.mean():.3f}) done]", flush=True)
    results["biased_imbal_gt1"] = biased

    # 3. Bulk microcanonical shell control (strip spectrum edges!)
    bulk = {}
    for N, Sz2 in [(10, 0), (12, 2), (14, 0)]:
        H_csr, _, imbal, _ = build_xxz_sparse(N, Sz2, 0.8, 0.5)
        evals, evecs = eigh(H_csr.toarray())
        D = len(evals)
        i0 = np.where(imbal > 0)[0]
        b_ent = {}
        for fname, lo, hi in [("BULK_50", D // 4, 3 * D // 4), ("BULK_30", int(0.35 * D), int(0.65 * D))]:
            ev_s = evals[lo:hi]
            V_s = evecs[:, lo:hi]
            M0 = V_s[i0, :].T @ V_s[i0, :]
            me, mv = eigh(M0)
            i0s = np.where(me > 0.5)[0]
            b_ent[fname] = {}
            for dt in [5.0, 20.0]:
                U_m = mv.T @ (np.exp(-1j * ev_s * dt)[:, None] * mv)
                T0 = U_m[np.ix_(i0s, i0s)]
                if len(i0s) <= 450:
                    w = np.sort(np.abs(np.linalg.eigvals(T0)))[::-1][:5]
                else:
                    w = np.sort(np.abs(sp_eigs(T0, k=5, which="LM", return_eigenvectors=False)))[::-1]
                M = np.eye(len(i0s), dtype=np.complex128)
                pk = {}
                for k in range(1, 31):
                    M = T0 @ M
                    M /= np.linalg.norm(M, "fro")
                    if k in [5, 10, 20, 30]:
                        G = M.conj().T @ M
                        pk[str(k)] = float(np.sum(np.abs(G) ** 2) / (np.trace(G).real ** 2))
                b_ent[fname][str(dt)] = {
                    "Ds": int(len(ev_s)), "D0s": int(len(i0s)),
                    "top5_abs_lam": [float(x) for x in w],
                    "P_T0k": pk,
                }
        bulk[str(N)] = b_ent
        print(f"[XXZ bulk shell N={N} done]", flush=True)
    results["bulk_microcanonical"] = bulk

    # 4. 3-way coarse-graining (Sz_L - Sz_R < -1, in [-1, 1], > 1) at N=10, 12 (L=1..6)
    three_way = {}
    for N, Sz2 in [(10, 0), (12, 2)]:
        H_csr, _, imbal, _ = build_xxz_sparse(N, Sz2, 0.8, 0.5)
        evals, evecs = eigh(H_csr.toarray())
        D = len(evals)
        masks = [imbal < -1.0, np.abs(imbal) <= 1.0, imbal > 1.0]
        idxs = [np.where(m)[0] for m in masks]
        psi_dw = np.zeros(D, dtype=np.complex128); psi_dw[int(np.argmax(imbal))] = 1.0
        rng = np.random.default_rng(42)
        v = rng.standard_normal(D) + 1j * rng.standard_normal(D)
        psi_h = v / np.linalg.norm(v)
        tw_out = {"D": D, "ranks": [int(m.sum()) for m in masks], "by_state": {}}
        for sname, psi0 in [("DW", psi_dw), ("Haar", psi_h)]:
            tw_out["by_state"][sname] = {}
            for dt in [5.0, 20.0]:
                ap = make_ed_propagator(evals, evecs, dt)
                V = ap(psi0[:, None])
                hv = [V[idxs[b], :] for b in range(3)]
                rows = []
                for L in range(1, 7):
                    ws = [np.sum(np.abs(hv[b]) ** 2, axis=0) for b in range(3)]
                    gmax = 0.0
                    for b in range(3):
                        nz = ws[b] > 1e-30
                        if nz.sum() >= 2:
                            Vn = hv[b][:, nz] / np.sqrt(ws[b][nz])[None, :]
                            Gb = np.abs(Vn.conj().T @ Vn)
                            np.fill_diagonal(Gb, 0.0)
                            gmax = max(gmax, float(np.max(Gb)))
                    rows.append({"L": L, "t": float(L * dt), "gmax_all": gmax})
                    if L < 6:
                        tot = sum(len(w) for w in ws)
                        Vf = np.zeros((D, tot), dtype=np.complex128)
                        off = 0
                        for b in range(3):
                            Vf[idxs[b], off:off + len(ws[b])] = hv[b]
                            off += len(ws[b])
                        Vn = ap(Vf)
                        hv = [Vn[idxs[b], :] for b in range(3)]
                tw_out["by_state"][sname][str(dt)] = rows
        three_way[str(N)] = tw_out
    results["three_way_coarse_graining"] = three_way

    save_json("xxz_controls.json", results)


def make_half_energy_ops(N, J=1.0, hx=-1.05, hz=0.5, hz0=0.15):
    """Fast factorized basis transforms for B0 = H_L - H_R (O(D * 2^{N/2}) instead of O(D^2))."""
    h = N // 2
    dL, dR = 1 << h, 1 << (N - h)
    HL = build_tilted_ising_sparse(h, J=J, hx=hx, hz=hz, hz0=hz0).toarray()
    HR = build_tilted_ising_sparse(N - h, J=J, hx=hx, hz=hz, hz0=0.0).toarray()
    eL, vL = eigh(HL)
    eR, vR = eigh(HR)
    diff = (eL[:, None] - eR[None, :]).T.ravel()
    mask0 = diff > 0

    def to_B(V):
        # V: (D,) or (D, m), index = iL + dL * iR -> reshape (dR, dL, m)
        if V.ndim == 1:
            return (vR.T @ V.reshape(dR, dL) @ vL).ravel()
        m = V.shape[1]
        X = V.reshape(dR, dL, m)
        Y = np.tensordot(vR.T, X, axes=(1, 0))  # (dR, dL, m)
        Z = np.einsum("la,rlm->ram", vL, Y)
        return Z.reshape(dR * dL, m)

    def from_B(V):
        if V.ndim == 1:
            return (vR @ V.reshape(dR, dL) @ vL.T).ravel()
        m = V.shape[1]
        X = V.reshape(dR, dL, m)
        Y = np.tensordot(vR, X, axes=(1, 0))
        Z = np.einsum("al,rlm->ram", vL, Y)
        return Z.reshape(dR * dL, m)

    return to_B, from_B, mask0, diff


def suite_ising_scaling():
    results = {"model": "OBC tilted-field Ising J=1.0, hx=-1.05, hz=0.5, hz0=0.15", "projectors": {}}
    # Exact ED for N = 6, 7, 8, 9, 10 (halfE: 6, 8, 10); sparse Chebyshev for N = 12, 14 (halfE: 12)
    for proj in ["halfZ", "site0", "halfE"]:
        p_out = {}
        ed_sizes = [(6, 10), (7, 10), (8, 10), (9, 9), (10, 9)] if proj != "halfE" else [(6, 10), (8, 10), (10, 9)]
        for N, Lmax in ed_sizes:
            t0 = time.time()
            H_csr = build_tilted_ising_sparse(N, J=1.0, hx=-1.05, hz=0.5, hz0=0.15)
            H_mat = H_csr.toarray()
            evals, evecs = eigh(H_mat)
            D = 1 << N
            idx = np.arange(D, dtype=np.int64)
            z0_diag = 1.0 - 2.0 * (idx & 1)
            VB = None
            if proj == "halfZ":
                mL = sum(1 - 2 * ((idx >> j) & 1) for j in range(N // 2))
                mR = sum(1 - 2 * ((idx >> j) & 1) for j in range(N // 2, N))
                obs_diag = (mL - mR).astype(np.float64)
                mask0 = obs_diag > 0
                e_in, H_in = evecs, H_mat
            elif proj == "site0":
                obs_diag = z0_diag.astype(np.float64)
                mask0 = (idx & 1) == 0
                e_in, H_in = evecs, H_mat
            else:  # halfE
                VB, mask0, obs_diag = build_ising_half_energy_basis(N, J=1.0, hx=-1.05, hz=0.5, hz0=0.15)
                e_in = VB.T @ evecs
                H_in = VB.T @ H_mat @ VB
                z0_diag = None

            dw = sum(1 << j for j in range(N // 2, N))
            psi_dw = np.zeros(D, dtype=np.complex128); psi_dw[dw] = 1.0
            neel = sum(1 << j for j in range(1, N, 2))
            psi_neel = np.zeros(D, dtype=np.complex128); psi_neel[neel] = 1.0
            if proj == "halfE":
                psi_dw = VB.T @ psi_dw
                psi_neel = VB.T @ psi_neel
            i0 = np.where(mask0)[0]
            rng = np.random.default_rng(42)
            psi_h = np.zeros(D, dtype=np.complex128)
            v = rng.standard_normal(len(i0)) + 1j * rng.standard_normal(len(i0))
            psi_h[i0] = v / np.linalg.norm(v)

            s_out = {}
            for sname, psi0 in [("DW", psi_dw), ("Neel", psi_neel), ("Haar+", psi_h)]:
                th = measure_thermalization_ed(
                    evals, e_in, H_in, mask0, psi0,
                    N=N if proj != "halfE" else None, is_full_basis=(proj != "halfE"),
                    z0_diag=z0_diag, tmax=40.0, dt_grid=0.2
                )
                by_dt = {}
                ext = {}
                for dt in [1.0, 2.0, 5.0, 20.0]:
                    ap = make_ed_propagator(evals, e_in, dt)
                    rows = compute_fine_histories(ap, mask0, psi0, dt, Lmax, compute_greedy=False)
                    by_dt[str(dt)] = {
                        "cross_all": extract_crossings(rows, "all"),
                        "cross_90": extract_crossings(rows, "0.9"),
                        "gmax_all": [r["gmax_all"] for r in rows],
                        "gmax_typ90": [r["typ"]["0.9"]["gmax"] for r in rows],
                        "gmean": [r["gmean"] for r in rows],
                        "best_ham_Lmax": rows[-1]["best_pair"]["ham"] if rows[-1]["best_pair"] else None,
                        "best_diff_Lmax": rows[-1]["best_pair"]["diff_pos"] if rows[-1]["best_pair"] else None,
                    }
                    if dt in [2.0, 5.0, 20.0]:
                        ex = track_extreme_pairs(ap, mask0, psi0, dt, Lmax=60)
                        ext[str(dt)] = {"cross_0": ex["cross_0"], "cross_1": ex["cross_1"],
                                        "ov0_at_20": ex["series"][18]["ov_0"],
                                        "ov0_at_40": ex["series"][38]["ov_0"],
                                        "ov0_at_60": ex["series"][58]["ov_0"],
                                        "log10_2L_w0L_at_40": ex["series"][38]["log10_2L_w0L"]}
                s_out[sname] = {"therm": {k: v for k, v in th.items() if not k.endswith("_sub")},
                                "by_dt": by_dt, "extreme": ext}
            t0_info = {}
            for dt in [2.0, 10.0, 20.0]:
                t0_info[str(dt)] = t0_spectral_info(evals, e_in, H_in, mask0, dt, obs_diag=obs_diag)
            p_out[str(N)] = {"D": D, "D0": int(len(i0)), "method": "ED", "states": s_out, "T0_modes": t0_info}
            print(f"[Ising {proj} N={N} done in {time.time() - t0:.1f}s]", flush=True)

        # Sparse Chebyshev for N=12 (all 3 projectors) and N=14 (halfZ, site0)
        cheb_specs = [(12, 8, [1.0, 2.0, 5.0, 20.0]), (14, 7, [1.0, 2.0, 5.0])] if proj != "halfE" else [(12, 8, [1.0, 2.0, 5.0, 20.0])]
        for N, Lmax, dts_c in cheb_specs:
            t0 = time.time()
            D = 1 << N
            H_csr = build_tilted_ising_sparse(N, J=1.0, hx=-1.05, hz=0.5, hz0=0.15)
            idx = np.arange(D, dtype=np.int64)
            z0_diag = 1.0 - 2.0 * (idx & 1)
            to_B = from_B = None
            if proj == "halfZ":
                mL = sum(1 - 2 * ((idx >> j) & 1) for j in range(N // 2))
                mR = sum(1 - 2 * ((idx >> j) & 1) for j in range(N // 2, N))
                mask0 = (mL - mR) > 0
            elif proj == "site0":
                mask0 = (idx & 1) == 0
            else:
                to_B, from_B, mask0, _ = make_half_energy_ops(N, J=1.0, hx=-1.05, hz=0.5, hz0=0.15)
            emin = float(eigsh(H_csr, k=1, which="SA", return_eigenvectors=False)[0])
            emax = float(eigsh(H_csr, k=1, which="LA", return_eigenvectors=False)[0])
            bounds = (emin, emax)
            dw = sum(1 << j for j in range(N // 2, N))
            psi_dw = np.zeros(D, dtype=np.complex128); psi_dw[dw] = 1.0
            neel = sum(1 << j for j in range(1, N, 2))
            psi_neel = np.zeros(D, dtype=np.complex128); psi_neel[neel] = 1.0
            if proj == "halfE":
                psi_dw = to_B(psi_dw)
                psi_neel = to_B(psi_neel)
            i0 = np.where(mask0)[0]
            rng = np.random.default_rng(42)
            psi_h = np.zeros(D, dtype=np.complex128)
            v = rng.standard_normal(len(i0)) + 1j * rng.standard_normal(len(i0))
            psi_h[i0] = v / np.linalg.norm(v)
            s_list = [("DW", psi_dw), ("Neel", psi_neel), ("Haar+", psi_h)] if N == 12 else [("DW", psi_dw), ("Haar+", psi_h)]
            # Build propagators once
            props = {}
            for dt in dts_c:
                ap_raw, _, K = make_cheb_propagator(H_csr, dt, bounds=bounds)
                if proj == "halfE":
                    def _wrap(V, _ap=ap_raw):
                        return to_B(_ap(from_B(V)))
                    props[dt] = (_wrap, K)
                else:
                    props[dt] = (ap_raw, K)
            s_out = {}
            for sname, psi0 in s_list:
                if proj == "halfE":
                    # Thermalization in halfE basis via factorized transform
                    ap_dt, _, _ = make_cheb_propagator(H_csr, 0.25, bounds=bounds)
                    psi = from_B(psi0)
                    ts = np.arange(161, dtype=np.float64) * 0.25
                    pt = np.zeros(161, dtype=np.float64)
                    for i in range(161):
                        pb = to_B(psi)
                        pt[i] = float(np.sum(np.abs(pb[mask0]) ** 2))
                        if i < 160:
                            psi = ap_dt(psi)
                    p_diag = float(np.mean(pt[80:]))
                    Hpsi = H_csr @ from_B(psi0)
                    Em = float(np.vdot(from_B(psi0), Hpsi).real)
                    Es = float(np.sqrt(max(0.0, float(np.vdot(Hpsi, Hpsi).real) - Em ** 2)))
                    th = _summarize_therm(ts, pt, p_diag, Em, Es, None, [], [], None, float(mask0.mean()))
                    th["p_diag_is_time_avg"] = True
                else:
                    th = measure_thermalization_cheb(H_csr, bounds, mask0, psi0, N=N, is_full_basis=True,
                                                     z0_diag=z0_diag, tmax=30.0, dt_grid=0.25)
                by_dt = {}
                ext = {}
                for dt in dts_c:
                    ap, K = props[dt]
                    rows = compute_fine_histories(ap, mask0, psi0, dt, Lmax, compute_greedy=False)
                    by_dt[str(dt)] = {
                        "cheb_K": K,
                        "cross_all": extract_crossings(rows, "all"),
                        "cross_90": extract_crossings(rows, "0.9"),
                        "gmax_all": [r["gmax_all"] for r in rows],
                        "gmax_typ90": [r["typ"]["0.9"]["gmax"] for r in rows],
                        "gmean": [r["gmean"] for r in rows],
                        "best_ham_Lmax": rows[-1]["best_pair"]["ham"] if rows[-1]["best_pair"] else None,
                        "best_diff_Lmax": rows[-1]["best_pair"]["diff_pos"] if rows[-1]["best_pair"] else None,
                    }
                    if dt in [2.0, 5.0, 20.0]:
                        ex = track_extreme_pairs(ap, mask0, psi0, dt, Lmax=50)
                        ext[str(dt)] = {"cross_0": ex["cross_0"], "cross_1": ex["cross_1"],
                                        "ov0_at_20": ex["series"][18]["ov_0"],
                                        "ov0_at_40": ex["series"][38]["ov_0"],
                                        "log10_2L_w0L_at_40": ex["series"][38]["log10_2L_w0L"]}
                s_out[sname] = {"therm": {k: v for k, v in th.items() if not k.endswith("_sub")},
                                "by_dt": by_dt, "extreme": ext}
            p_out[str(N)] = {"D": D, "D0": int(len(i0)), "method": "Chebyshev", "states": s_out}
            print(f"[Ising {proj} N={N} (Cheb) done in {time.time() - t0:.1f}s]", flush=True)

        results["projectors"][proj] = p_out
    save_json("ising_scaling.json", results)


def suite_haar_weingarten():
    rng = np.random.default_rng(12345)
    # 1. Exact annealed Weingarten formula vs MC independent Haar steps & fixed Haar U
    def exact_P_ann(D, r0, k):
        lp = (r0 * (r0 + 1) / (D * (D + 1))) ** k
        lm = (r0 * (r0 - 1) / (D * (D - 1))) ** k
        A = D * (D + 1) * lp
        B = D * (D - 1) * lm
        return float((A - B) / (A + B))

    purity_cmp = {}
    for D, r0 in [(40, 20), (80, 40), (80, 24), (160, 80)]:
        ks = [1, 2, 4, 6, 8, 10]
        p_indep = np.zeros(max(ks))
        n_mc = 100
        for _ in range(n_mc):
            M = np.eye(D, dtype=np.complex128)
            for k in range(max(ks)):
                U = unitary_group.rvs(D, random_state=rng)
                M = np.vstack([U[:r0, :] @ M, np.zeros((D - r0, D), dtype=np.complex128)])
                if (k + 1) in ks:
                    sv = svdvals(M)
                    p_indep[k] += float(np.sum(sv ** 4) / (np.sum(sv ** 2) ** 2))
        p_indep /= n_mc
        p_fixed = np.zeros(max(ks))
        n_fx = 25
        for _ in range(n_fx):
            U = unitary_group.rvs(D, random_state=rng)
            T0 = U[:r0, :r0]
            M = np.eye(r0, dtype=np.complex128)
            for k in range(max(ks)):
                M = T0 @ M
                if (k + 1) in ks:
                    sv = svdvals(M)
                    p_fixed[k] += float(np.sum(sv ** 4) / (np.sum(sv ** 2) ** 2))
        p_fixed /= n_fx
        p0 = r0 / D
        purity_cmp[f"D{D}_r{r0}"] = {
            "k": ks,
            "exact_ann": [exact_P_ann(D, r0, k) for k in ks],
            "asymp": [float((1.0 + k * (1.0 - p0) / p0) / D) for k in ks],
            "mc_indep": [float(p_indep[k - 1]) for k in ks],
            "mc_fixed_U": [float(p_fixed[k - 1]) for k in ks],
        }

    # 2. Full fixed-Haar-U history G_max vs sqrt(L(L-1)ln(2)/D) across D=20,56,120,252,500,792
    haar_gmax = {}
    for D in [20, 56, 120, 252, 500, 792]:
        D0 = D // 2
        U = unitary_group.rvs(D, random_state=rng)
        mask0 = np.zeros(D, dtype=bool); mask0[:D0] = True
        psi0 = np.zeros(D, dtype=np.complex128); psi0[0] = 1.0
        Lmax = 10 if D <= 500 else 10
        rows = compute_fine_histories(lambda V: U @ V, mask0, psi0, 1.0, Lmax, compute_greedy=False)
        # Also top |lam| of T0
        w = np.sort(np.abs(np.linalg.eigvals(U[:D0, :D0])))[::-1][:3]
        haar_gmax[str(D)] = {
            "D": D, "D0": D0,
            "top3_abs_lam_T0": [float(x) for x in w],
            "cross_all": extract_crossings(rows, "all"),
            "gmax_all": [r["gmax_all"] for r in rows],
            "gmean": [r["gmean"] for r in rows],
            "rayleigh_pred": [float(np.sqrt(L * (L - 1) * np.log(2.0) / D)) if L >= 2 else 0.0 for L in range(1, Lmax + 1)],
        }
        print(f"[Haar D={D} done: gmax(L=10)={rows[-1]['gmax_all']:.3f} vs pred={haar_gmax[str(D)]['rayleigh_pred'][-1]:.3f}]", flush=True)

    # 3. Verify L=2 Hamming-1 squared overlap expectation = (1 - p2) / (p2 * D)
    l2_check = {}
    for D, r2 in [(40, 20), (80, 24), (80, 60)]:
        p2 = r2 / D
        n_s = 2000
        vals = []
        phi0 = np.zeros(D, dtype=np.complex128); phi0[0] = 1.0
        phi1 = np.zeros(D, dtype=np.complex128); phi1[1] = 1.0
        for _ in range(n_s):
            U = unitary_group.rvs(D, random_state=rng)
            u0 = U[:r2, 0]
            u1 = U[:r2, 1]
            vals.append(float(abs(np.vdot(u0, u1)) ** 2 / (np.vdot(u0, u0).real * np.vdot(u1, u1).real)))
        l2_check[f"D{D}_r{r2}"] = {
            "mc_mean": float(np.mean(vals)),
            "mc_se": float(np.std(vals) / np.sqrt(n_s)),
            "theory": float((1.0 - p2) / (p2 * D)),
        }

    save_json("haar_and_weingarten.json", {
        "purity_comparison": purity_cmp,
        "fixed_haar_gmax": haar_gmax,
        "L2_overlap_check": l2_check,
    })


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--suite", default="all",
                   choices=["all", "chaos", "xxz", "xxz_controls", "ising", "haar"])
    args = p.parse_args()
    t_all = time.time()
    if args.suite in ("all", "chaos"):
        suite_chaos()
    if args.suite in ("all", "haar"):
        suite_haar_weingarten()
    if args.suite in ("all", "xxz"):
        suite_xxz_scaling()
    if args.suite in ("all", "xxz_controls"):
        suite_xxz_controls()
    if args.suite in ("all", "ising"):
        suite_ising_scaling()
    print(f"[ALL REQUESTED SUITES DONE in {time.time() - t_all:.1f}s]", flush=True)


if __name__ == "__main__":
    main()
