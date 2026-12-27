"""Stage 2: Exact two-photon interacting quantum walk in the 2D Lin-Yi-Xue (2023) lattice.

Provides the shared exact two-photon propagator (`evolve_two_photon`), observable evaluator
(`two_photon_observables`), Fock-basis cross-check (`verify_sym2_matrix_vs_fock`), and
Lippmann-Schwinger / ED helpers imported by the wide-lattice production drivers
`twophoton_clean_and_spectrum.py`, `run_headon_2ph.py`, and `extra_checks.py`.

Uses the exact symmetric matrix representation Psi_{ab} = Psi_{ba} (a, b in 0..M-1,
M = 2 * Lx * Ly) for two indistinguishable bosons:
    |Psi> = (1 / sqrt(2)) sum_{a,b} Psi_{ab} a^dag b^dag |0>
which satisfies:
    - Norm:              <Psi|Psi> = ||Psi||_F^2 = sum_{a,b} |Psi_{ab}|^2
    - Linear step:       Psi -> U_1 Psi U_1^T
    - Bin-wise Hubbard:  K_U = exp(i (U/2) sum_a n_a (n_a - 1))  <=>  Psi_{aa} -> e^{iU} Psi_{aa}
    - Marginal density:  <n_a> = 2 sum_b |Psi_{ab}|^2
    - Coincidence G^(2): G^(2)(a,b) = <a^dag b^dag b a> = 2 |Psi_{ab}|^2
    - Doublon fraction:  P_doub = sum_a |Psi_{aa}|^2 / ||Psi||_F^2

Includes:
  2A. Machine-precision self-check against explicit Fock-basis Sym^2 sparse matrix (small lattice).
  2B. Hermitian two-photon dynamics comparing U in {0, pi/4, pi/2, 3pi/4, pi, -pi/4, -pi/2}
      from identical initial states:
        (i)   Both photons in same gap+ chiral edge wavepacket (sigma_y = 1.5 and 3.0).
        (ii)  Both photons injected at the same edge site (0, 0) in (|0>+i|1>)/sqrt(2),
              and pure |0> state (Lin-Yi-Xue 2023 single-site input).
        (iii) Head-on two-photon collision: one gap+ photon (-y) + one gap- photon (+y).
  2C. Lossy non-Hermitian two-photon walk (gx=gy=0.1 and gx=0, gy=0.1, passive M_j'):
      tracks BOTH raw two-photon no-jump survival S_2(t, U) AND postselected conditional
      marginal density, edge survival, chirality, doublon fraction, and g^(2)(y1, y2).
  2D. Exact K_y-resolved two-photon bound-state (doublon) spectrum via the exact Hermitian
      rank-2Lx Lippmann-Schwinger secular equation:
          H_eff(E, K_y) v = -(1/2) cot(U/2) v,
      cross-checked against direct Sym^2 exact diagonalization at fixed K_y!
  2E. Site-wise cross-polarization interaction variant & finite-size convergence check.

Saves compact JSON summaries to data/twophoton_results.json
and selected correlation maps / time series to data/twophoton_data.npz.
"""

from __future__ import annotations

import json
import os
import sys
import time
from pathlib import Path

import numpy as np
from scipy import sparse

try:
    from numba import njit, prange
    _HAS_NUMBA = True
except Exception:
    _HAS_NUMBA = False

_USE_NUMBA_PAR = _HAS_NUMBA and int(os.environ.get("NUMBA_NUM_THREADS", "1")) > 1

if _HAS_NUMBA:
    @njit(parallel=_USE_NUMBA_PAR, cache=False)
    def _two_photon_step_numba(indptr, indices, data, Psi, tmp, out, eU, cross_pol):
        M = len(indptr) - 1
        if eU != 1.0 + 0j:
            for i in prange(M):
                Psi[i, i] *= eU
            if cross_pol:
                for k in prange(M // 2):
                    i0 = 2 * k
                    Psi[i0, i0 + 1] *= eU
                    Psi[i0 + 1, i0] *= eU
        for i in prange(M):
            p0 = indptr[i]
            p1 = indptr[i + 1]
            for j in range(M):
                s = 0j
                for p in range(p0, p1):
                    s += data[p] * Psi[indices[p], j]
                tmp[i, j] = s
        for i in prange(M):
            for j in range(M):
                p0 = indptr[j]
                p1 = indptr[j + 1]
                s = 0j
                for p in range(p0, p1):
                    s += tmp[i, indices[p]] * data[p]
                out[i, j] = s

    @njit(parallel=_USE_NUMBA_PAR, cache=False)
    def _accumulate_obs_numba(Psi, nx, ly, edge_mask):
        """Single-pass zero-allocation accumulation of exact two-photon observables."""
        P_xx = np.zeros((nx, nx), dtype=np.float64)
        p1_xy = np.zeros((nx, ly), dtype=np.float64)
        G2_yy = np.zeros((ly, ly), dtype=np.float64)
        G2_edge_yy = np.zeros((ly, ly), dtype=np.float64)
        diag_xy = np.zeros((nx, ly), dtype=np.float64)
        p_doub_site_arr = np.zeros(nx, dtype=np.float64)

        # Accumulate per ix1 to stay race-free under prange
        G2_yy_per_x = np.zeros((nx, ly, ly), dtype=np.float64)
        G2_edge_per_x = np.zeros((nx, ly, ly), dtype=np.float64)

        for ix1 in prange(nx):
            e1 = edge_mask[ix1]
            ds_local = 0.0
            for iy1 in range(ly):
                base1 = (ix1 * ly + iy1) * 2
                # Bin-wise doublon at (ix1, iy1)
                v00 = Psi[base1, base1]
                v11 = Psi[base1 + 1, base1 + 1]
                d00 = v00.real * v00.real + v00.imag * v00.imag
                d11 = v11.real * v11.real + v11.imag * v11.imag
                diag_xy[ix1, iy1] = d00 + d11
                v01 = Psi[base1, base1 + 1]
                v10 = Psi[base1 + 1, base1]
                ds_local += d00 + d11 + (v01.real * v01.real + v01.imag * v01.imag) + (v10.real * v10.real + v10.imag * v10.imag)

                s_xy = 0.0
                for ix2 in range(nx):
                    e12 = e1 and edge_mask[ix2]
                    s_xx = 0.0
                    for iy2 in range(ly):
                        base2 = (ix2 * ly + iy2) * 2
                        a00 = Psi[base1, base2]
                        a01 = Psi[base1, base2 + 1]
                        a10 = Psi[base1 + 1, base2]
                        a11 = Psi[base1 + 1, base2 + 1]
                        w = (
                            a00.real * a00.real + a00.imag * a00.imag
                            + a01.real * a01.real + a01.imag * a01.imag
                            + a10.real * a10.real + a10.imag * a10.imag
                            + a11.real * a11.real + a11.imag * a11.imag
                        )
                        s_xx += w
                        G2_yy_per_x[ix1, iy1, iy2] += w
                        if e12:
                            G2_edge_per_x[ix1, iy1, iy2] += w
                    P_xx[ix1, ix2] += s_xx
                    s_xy += s_xx
                p1_xy[ix1, iy1] = s_xy
            p_doub_site_arr[ix1] = ds_local

        for ix1 in range(nx):
            G2_yy += G2_yy_per_x[ix1]
            if edge_mask[ix1]:
                G2_edge_yy += G2_edge_per_x[ix1]
        return P_xx, p1_xy, G2_yy, G2_edge_yy, diag_xy, float(p_doub_site_arr.sum())

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from lyx_model import build_U_ky, build_U_sparse_2d, build_exact_band_edge_wavepacket, x_coords
from meanfield_kerr import GAP_MINUS_E0, GAP_PLUS_E0, VY_GAP_PLUS_0, project_even_sublattice

DATA_DIR = HERE / "data"
DATA_DIR.mkdir(parents=True, exist_ok=True)


def verify_sym2_matrix_vs_fock() -> dict:
    """Exact cross-check of Psi -> U Psi U^T + diag phase against explicit Sym^2 Fock basis."""
    nx_h, ly = 2, 3  # Lx=5, Ly=3, M=30, dim Sym^2 = 465
    U_sp, xs, ys = build_U_sparse_2d(nx_h, ly, alpha0=1.0 / 3.0, gamma_x=0.05, gamma_y=0.08, pbc_x=False, pbc_y=True, passive=True)
    M = U_sp.shape[0]
    U_d = U_sp.toarray()
    U_int = 1.37

    # Explicit orthonormal Sym^2 basis (a <= b)
    pairs = [(a, b) for a in range(M) for b in range(a, M)]
    idx_map = {p: i for i, p in enumerate(pairs)}
    dim2 = len(pairs)

    rng = np.random.default_rng(123)
    phi = rng.normal(size=M) + 1j * rng.normal(size=M)
    phi /= np.linalg.norm(phi)

    Psi = np.outer(phi, phi)
    # Build corresponding Fock vector c_ab
    c = np.zeros(dim2, dtype=np.complex128)
    for i, (a, b) in enumerate(pairs):
        c[i] = Psi[a, b] if a == b else np.sqrt(2.0) * Psi[a, b]

    # Explicit Fock evolution step (slow reference, small M=30)
    def fock_step(cv: np.ndarray) -> np.ndarray:
        # Apply K_U
        cv2 = cv.copy()
        for i, (a, b) in enumerate(pairs):
            if a == b:
                cv2[i] *= np.exp(1j * U_int)
        # Reconstruct symmetric matrix from cv2, or apply U_d x U_d directly on basis vectors
        out_m = np.zeros((M, M), dtype=np.complex128)
        for i, (a, b) in enumerate(pairs):
            if abs(cv2[i]) == 0.0:
                continue
            if a == b:
                out_m += cv2[i] * np.outer(U_d[:, a], U_d[:, a])
            else:
                out_m += (cv2[i] / np.sqrt(2.0)) * (np.outer(U_d[:, a], U_d[:, b]) + np.outer(U_d[:, b], U_d[:, a]))
        c_out = np.zeros(dim2, dtype=np.complex128)
        for i, (a, b) in enumerate(pairs):
            c_out[i] = out_m[a, b] if a == b else np.sqrt(2.0) * out_m[a, b]
        return c_out

    diag_idx = np.arange(M)
    eU = np.exp(1j * U_int)
    for _ in range(8):
        # Matrix method
        Psi[diag_idx, diag_idx] *= eU
        Psi = U_sp @ (U_sp @ Psi).T
        Psi = Psi.T
        # Fock method
        c = fock_step(c)

    c_from_mat = np.array([Psi[a, b] if a == b else np.sqrt(2.0) * Psi[a, b] for (a, b) in pairs])
    err_state = float(np.linalg.norm(c_from_mat - c) / np.linalg.norm(c))
    err_sym = float(np.max(np.abs(Psi - Psi.T)))
    err_norm = float(abs(np.sum(np.abs(Psi) ** 2) - np.sum(np.abs(c) ** 2)))

    # Also verify exact Hermitian norm conservation at gamma=0
    U_h, _, _ = build_U_sparse_2d(nx_h, ly, alpha0=1.0 / 3.0, pbc_x=True, pbc_y=True)
    Ph = np.outer(phi, phi)
    for _ in range(10):
        Ph[diag_idx, diag_idx] *= eU
        Ph = (U_h @ (U_h @ Ph).T).T
    err_unit = float(abs(np.sum(np.abs(Ph) ** 2) - 1.0))
    return {
        "M": M,
        "dim_sym2": dim2,
        "err_vs_fock_8steps": err_state,
        "err_symmetry": err_sym,
        "err_norm_match": err_norm,
        "err_unitarity_10steps": err_unit,
    }


def _accumulate_obs_numpy(Psi: np.ndarray, nx: int, ly: int, edge_mask: np.ndarray):
    """Low-memory chunked NumPy fallback matching _accumulate_obs_numba to machine precision."""
    P_xx = np.zeros((nx, nx), dtype=np.float64)
    p1_xy = np.zeros((nx, ly), dtype=np.float64)
    G2_yy = np.zeros((ly, ly), dtype=np.float64)
    G2_edge_yy = np.zeros((ly, ly), dtype=np.float64)
    diag_xy = np.zeros((nx, ly), dtype=np.float64)
    p_doub_site = 0.0
    diag_vals = np.abs(np.diag(Psi)) ** 2
    diag_xy = diag_vals.reshape(nx, ly, 2).sum(axis=2)
    stride = 2 * ly
    for ix1 in range(nx):
        block = Psi[ix1 * stride : (ix1 + 1) * stride, :].reshape(ly, 2, nx, ly, 2)
        w = (block.real * block.real + block.imag * block.imag).sum(axis=(1, 4))  # (ly, nx, ly)
        P_xx[ix1, :] = w.sum(axis=(0, 2))
        p1_xy[ix1, :] = w.sum(axis=(1, 2))
        G2_yy += w.sum(axis=1)
        if edge_mask[ix1]:
            G2_edge_yy += w[:, edge_mask, :].sum(axis=1)
        iy_idx = np.arange(ly)
        p_doub_site += float(w[iy_idx, ix1, iy_idx].sum())
    return P_xx, p1_xy, G2_yy, G2_edge_yy, diag_xy, p_doub_site


def two_photon_observables(
    Psi: np.ndarray,
    nx: int,
    ly: int,
    xs: np.ndarray,
    ys: np.ndarray,
    y0_init: float,
    edge_w: int = 2,
    return_g2: bool = False,
) -> dict:
    """Compute exact two-photon observables from symmetric matrix Psi (M x M)."""
    edge_mask = np.abs(xs) <= edge_w
    if _HAS_NUMBA:
        P_xx_raw, p1_xy_raw, G2_yy_raw, G2_edge_raw, diag_xy, p_doub_site_raw = _accumulate_obs_numba(
            Psi, nx, ly, edge_mask
        )
    else:
        P_xx_raw, p1_xy_raw, G2_yy_raw, G2_edge_raw, diag_xy, p_doub_site_raw = _accumulate_obs_numpy(
            Psi, nx, ly, edge_mask
        )

    S2 = float(P_xx_raw.sum())
    norm_fac = max(S2, 1e-300)

    P_doub_bin = float(diag_xy.sum() / norm_fac)
    P_doub_site = float(p_doub_site_raw / norm_fac)

    # Edge / bulk pair breakdown
    P_xx = P_xx_raw / norm_fac
    P_ee = float(P_xx[np.ix_(edge_mask, edge_mask)].sum())
    P_bb = float(P_xx[np.ix_(~edge_mask, ~edge_mask)].sum())
    P_eb = float(1.0 - P_ee - P_bb)

    # Single-photon marginal (normalized to sum to 1 for conditional distribution)
    p1_xy = p1_xy_raw / norm_fac  # exact (1/2) <n(x,y)> / S2
    P_edge1 = float(p1_xy[edge_mask, :].sum())
    P_edge1_w1 = float(p1_xy[np.abs(xs) <= 1, :].sum())
    p1_y = p1_xy.sum(axis=0)
    p1_x = p1_xy.sum(axis=1)
    boundary_x_prob = float(p1_x[0] + p1_x[-1])

    dy0 = (ys - y0_init + 0.5 * ly) % ly - 0.5 * ly
    y_cm = float(y0_init + np.sum(p1_y * dy0))
    y_var = float(np.sum(p1_y * ((dy0 - (y_cm - y0_init)) ** 2)))
    P_neg = float(p1_xy[np.ix_(edge_mask, dy0 < -1.0)].sum())
    P_pos = float(p1_xy[np.ix_(edge_mask, dy0 > 1.0)].sum())

    # Doublon center-of-mass and edge fraction
    d_sum = float(diag_xy.sum())
    if d_sum > 1e-18:
        d_xy = diag_xy / d_sum
        P_doub_edge = float(d_xy[edge_mask, :].sum())
        y_doub = float(y0_init + np.sum(d_xy.sum(axis=0) * dy0))
    else:
        P_doub_edge = 0.0
        y_doub = y_cm

    # G^(2)(y1, y2) and relative separation distribution P(dy)
    G2_yy = G2_yy_raw / norm_fac  # (ly, ly), sums to 1
    rel_idx = np.arange(-(ly // 2), ly - (ly // 2))
    P_rel = np.zeros(ly, dtype=float)
    y2s = np.arange(ly)
    for idy, r in enumerate(rel_idx):
        y1s = (y2s + r) % ly
        P_rel[idy] = float(G2_yy[y1s, y2s].sum())
    mean_abs_dy = float(np.sum(P_rel * np.abs(rel_idx)))
    prob_dy0 = float(P_rel[ly // 2])

    # Edge-restricted g^(2)(0) = sum_{y} G2_edge(y,y) / sum_{y} p1_edge(y)^2
    G2_edge_yy = G2_edge_raw / norm_fac
    pe_norm = float(G2_edge_yy.sum())
    if pe_norm > 1e-12:
        G2_en = G2_edge_yy / pe_norm
        p1_ey = G2_en.sum(axis=1)
        denom = float(np.sum(p1_ey ** 2))
        g2_zero_edge = float(np.trace(G2_en) / denom) if denom > 1e-18 else 1.0
    else:
        g2_zero_edge = 0.0

    # Global g^(2)(0) in y
    denom_all = float(np.sum(p1_y ** 2))
    g2_zero_y = float(np.trace(G2_yy) / denom_all) if denom_all > 1e-18 else 1.0

    res = {
        "S2": S2,
        "P_edge1": P_edge1,
        "P_edge1_w1": P_edge1_w1,
        "P_ee": P_ee,
        "P_eb": P_eb,
        "P_bb": P_bb,
        "P_doub_bin": P_doub_bin,
        "P_doub_site": P_doub_site,
        "P_doub_edge": P_doub_edge,
        "P_neg": P_neg,
        "P_pos": P_pos,
        "y_cm": y_cm,
        "y_std": float(np.sqrt(max(y_var, 0.0))),
        "y_doub": y_doub,
        "mean_abs_dy": mean_abs_dy,
        "prob_dy0": prob_dy0,
        "g2_zero_y": g2_zero_y,
        "g2_zero_edge": g2_zero_edge,
        "x_cm": float(np.sum(p1_x * xs)),
        "boundary_x_prob": boundary_x_prob,
    }
    if return_g2:
        res["G2_yy"] = G2_yy
        res["p1_xy"] = p1_xy
        res["P_rel"] = P_rel
        res["rel_idx"] = rel_idx
        res["diag_xy"] = diag_xy / norm_fac
    return res


def _ref_overlap(ref_entry, Psi: np.ndarray, norm_Psi: float) -> float:
    """Exact normalized overlap |<Psi_ref|Psi>| / (||Psi_ref|| ||Psi||) supporting compact rank-1/rank-2 refs."""
    if norm_Psi <= 1e-300:
        return 0.0
    if isinstance(ref_entry, tuple):
        kind = ref_entry[0]
        if kind == "rank1":
            phi = ref_entry[1]
            n_ref = float(np.sum(np.abs(phi) ** 2))
            if n_ref <= 1e-300:
                return 0.0
            inner = np.vdot(phi, Psi @ np.conj(phi))
            return float(abs(inner) / (n_ref * norm_Psi))
        if kind == "rank2":
            p1, p2 = ref_entry[1], ref_entry[2]
            n1 = float(np.sum(np.abs(p1) ** 2))
            n2 = float(np.sum(np.abs(p2) ** 2))
            c12 = np.vdot(p1, p2)
            n_ref = float(np.sqrt(max(2.0 * n1 * n2 + 2.0 * (abs(c12) ** 2), 0.0)))
            if n_ref <= 1e-300:
                return 0.0
            inner = np.vdot(p1, Psi @ np.conj(p2)) + np.vdot(p2, Psi @ np.conj(p1))
            return float(abs(inner) / (n_ref * norm_Psi))
    n_ref = float(np.linalg.norm(ref_entry))
    if n_ref <= 1e-300:
        return 0.0
    return float(abs(np.vdot(ref_entry, Psi)) / (n_ref * norm_Psi))


def evolve_two_photon(
    Psi0: np.ndarray | None,
    U_sp: sparse.csr_matrix,
    nx: int,
    ly: int,
    xs: np.ndarray,
    ys: np.ndarray,
    U_int: float,
    T: int,
    y0_init: float = 0.0,
    cross_pol: bool = False,
    Psi_ref_hist: list | None = None,
    record_every: int = 1,
    store_final_g2: bool = False,
    init_vecs: tuple | None = None,
) -> dict:
    """Exact two-photon evolution Psi -> (U_1 x U_1) K_U Psi.

    If init_vecs is provided as ('rank1', phi0) or ('rank2', phi1, phi2):
      - For U_int == 0, evolves 1D single-particle state(s) exactly (O(M) per step) and returns
        compact 1D reference snapshots (avoiding O(T * M^2) memory).
      - For U_int != 0, constructs Psi0 directly from init_vecs if Psi0 is None.
    """
    M = U_sp.shape[0]
    fast_free = (U_int == 0.0) and (init_vecs is not None)

    if fast_free:
        kind = init_vecs[0]
        if kind == "rank1":
            v1 = init_vecs[1].copy()
            v2 = None
            scale_r2 = 1.0
        elif kind == "rank2":
            v1 = init_vecs[1].copy()
            v2 = init_vecs[2].copy()
            n1 = float(np.sum(np.abs(v1) ** 2))
            n2 = float(np.sum(np.abs(v2) ** 2))
            c12 = np.vdot(v1, v2)
            scale_r2 = 1.0 / np.sqrt(2.0 * n1 * n2 + 2.0 * (abs(c12) ** 2))
        else:
            raise ValueError(f"Unknown init_vecs kind: {kind}")
        Psi = None
        tmp = None
        out_buf = None
    else:
        if Psi0 is None:
            if init_vecs is None:
                raise ValueError("Must supply Psi0 or init_vecs")
            if init_vecs[0] == "rank1":
                Psi = np.outer(init_vecs[1], init_vecs[1])
            elif init_vecs[0] == "rank2":
                Psi = np.outer(init_vecs[1], init_vecs[2]) + np.outer(init_vecs[2], init_vecs[1])
                Psi /= np.linalg.norm(Psi)
            else:
                raise ValueError(f"Unknown init_vecs kind: {init_vecs[0]}")
        else:
            Psi = np.ascontiguousarray(Psi0.copy())
        tmp = np.empty_like(Psi) if _HAS_NUMBA else None
        out_buf = np.empty_like(Psi) if _HAS_NUMBA else None

    diag_idx = np.arange(M)
    eU = np.exp(1j * U_int)
    if cross_pol:
        i0 = np.arange(0, M, 2)
        i1 = i0 + 1

    ts = []
    hist = {k: [] for k in [
        "S2", "P_edge1", "P_ee", "P_eb", "P_bb", "P_doub_bin", "P_doub_site",
        "P_neg", "P_pos", "y_cm", "y_std", "y_doub", "mean_abs_dy", "prob_dy0",
        "g2_zero_y", "g2_zero_edge", "x_cm", "boundary_x_prob", "overlap_U0",
    ]}
    snapshots = [] if (Psi_ref_hist is None and U_int == 0.0) else None

    for t in range(T + 1):
        if t % record_every == 0 or t == T:
            if fast_free:
                if init_vecs[0] == "rank1":
                    Psi_cur = np.outer(v1, v1)
                else:
                    Psi_cur = (np.outer(v1, v2) + np.outer(v2, v1)) * scale_r2
            else:
                Psi_cur = Psi
            obs = two_photon_observables(Psi_cur, nx, ly, xs, ys, y0_init, return_g2=(store_final_g2 and t == T))
            ts.append(t)
            for k in hist:
                if k != "overlap_U0":
                    hist[k].append(obs[k])
            if Psi_ref_hist is not None:
                ref = Psi_ref_hist[len(ts) - 1]
                ov = _ref_overlap(ref, Psi_cur, np.sqrt(max(obs["S2"], 0.0)))
                hist["overlap_U0"].append(float(ov))
            else:
                hist["overlap_U0"].append(1.0)
                if snapshots is not None:
                    if fast_free:
                        if init_vecs[0] == "rank1":
                            snapshots.append(("rank1", v1.copy()))
                        else:
                            snapshots.append(("rank2", v1.copy(), v2.copy()))
                    else:
                        snapshots.append(Psi_cur.copy())
        if t < T:
            if fast_free:
                v1 = U_sp @ v1
                if v2 is not None:
                    v2 = U_sp @ v2
            elif _HAS_NUMBA:
                _two_photon_step_numba(U_sp.indptr, U_sp.indices, U_sp.data, Psi, tmp, out_buf, eU, cross_pol)
                Psi, out_buf = out_buf, Psi
            else:
                if U_int != 0.0:
                    Psi[diag_idx, diag_idx] *= eU
                    if cross_pol:
                        Psi[i0, i1] *= eU
                        Psi[i1, i0] *= eU
                Psi = (U_sp @ (U_sp @ Psi).T).T

    out = {
        "ts": np.array(ts),
        "hist": {k: np.array(v) for k, v in hist.items()},
        "summary": {
            "U": float(U_int),
            "T": int(T),
            "S2_final": float(hist["S2"][-1]),
            "P_edge1_final": float(hist["P_edge1"][-1]),
            "P_edge1_min": float(min(hist["P_edge1"])),
            "P_ee_final": float(hist["P_ee"][-1]),
            "P_eb_final": float(hist["P_eb"][-1]),
            "P_bb_final": float(hist["P_bb"][-1]),
            "P_doub_bin_init": float(hist["P_doub_bin"][0]),
            "P_doub_bin_final": float(hist["P_doub_bin"][-1]),
            "P_doub_bin_max": float(max(hist["P_doub_bin"])),
            "P_doub_site_final": float(hist["P_doub_site"][-1]),
            "P_neg_final": float(hist["P_neg"][-1]),
            "P_pos_final": float(hist["P_pos"][-1]),
            "y_cm_final": float(hist["y_cm"][-1]),
            "y_doub_final": float(hist["y_doub"][-1]),
            "v_mean": float((hist["y_cm"][-1] - hist["y_cm"][0]) / T),
            "v_doub_mean": float((hist["y_doub"][-1] - hist["y_doub"][0]) / T),
            "y_std_final": float(hist["y_std"][-1]),
            "mean_abs_dy_init": float(hist["mean_abs_dy"][0]),
            "mean_abs_dy_final": float(hist["mean_abs_dy"][-1]),
            "prob_dy0_init": float(hist["prob_dy0"][0]),
            "prob_dy0_final": float(hist["prob_dy0"][-1]),
            "g2_zero_y_final": float(hist["g2_zero_y"][-1]),
            "g2_zero_edge_final": float(hist["g2_zero_edge"][-1]),
            "overlap_U0_final": float(hist["overlap_U0"][-1]),
            "overlap_U0_min": float(min(hist["overlap_U0"])),
            "x_cm_final": float(hist["x_cm"][-1]),
            "boundary_x_prob_final": float(hist["boundary_x_prob"][-1]),
        },
        "snapshots": snapshots,
    }
    if store_final_g2:
        out["final_g2"] = obs["G2_yy"]
        out["final_p1_xy"] = obs["p1_xy"]
        out["final_P_rel"] = obs["P_rel"]
        out["rel_idx"] = obs["rel_idx"]
        out["final_diag_xy"] = obs["diag_xy"]
    return out


def compute_exact_two_photon_spectrum_ky(
    Ky: float,
    nx_half: int = 4,
    ly: int = 11,
    U_int: float = np.pi,
    alpha0: float = 1.0 / 3.0,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Exact diagonalization of Sym^2 two-photon Floquet operator U_2(K_y; U) for small (nx_half, ly).

    Uses odd ly and relative coordinate r = (y1 - y2) mod ly.
    Returns (E_vals, doublon_weight, edge_weight).
    """
    assert ly % 2 == 1
    xs = x_coords(nx_half)
    nx = len(xs)
    ns = 2 * nx
    r_max = (ly - 1) // 2

    # Build basis (a, b, r) where r=0 => a<=b, 1<=r<=r_max => all a,b
    # For odd ly, k1 in 2pi*m/ly, k2 = (Ky - k1) mod 2pi.
    # Canonical pair: (k1_idx, k2_idx) with k1_idx < k2_idx (all a,b), OR k1_idx == k2_idx (a<=b).
    ks = np.array([2.0 * np.pi * m / ly for m in range(ly)])
    # Map each m to m_partner = (m_K - m) % ly
    m_K = int(round(Ky * ly / (2.0 * np.pi))) % ly
    U1_list = [build_U_ky(k, nx_half=nx_half, alpha0=alpha0, pbc_x=False)[0] for k in ks]

    # Build orthonormal Sym^2 basis in momentum space:
    basis = []  # tuples (kind, m1, m2, a, b)
    # kind=0: m1==m2, a==b; kind=1: m1==m2, a<b; kind=2: m1<m2, all a,b
    for m1 in range(ly):
        m2 = (m_K - m1) % ly
        if m1 == m2:
            for a in range(ns):
                basis.append((0, m1, m2, a, a))
            for a in range(ns):
                for b in range(a + 1, ns):
                    basis.append((1, m1, m2, a, b))
        elif m1 < m2:
            for a in range(ns):
                for b in range(ns):
                    basis.append((2, m1, m2, a, b))
    dim = len(basis)
    idx_of = {(m1, m2, a, b): i for i, (_, m1, m2, a, b) in enumerate(basis)}

    # Build U2(0) block-diagonally by (m1, m2) pair
    U2 = np.zeros((dim, dim), dtype=np.complex128)
    for m1 in range(ly):
        m2 = (m_K - m1) % ly
        if m1 == m2:
            U = U1_list[m1]
            sub_idx = []
            sub_ab = []
            for a in range(ns):
                sub_idx.append(idx_of[(m1, m2, a, a)])
                sub_ab.append((a, a, 1.0))
            for a in range(ns):
                for b in range(a + 1, ns):
                    sub_idx.append(idx_of[(m1, m2, a, b)])
                    sub_ab.append((a, b, np.sqrt(2.0)))
            d_s = len(sub_idx)
            blk = np.zeros((d_s, d_s), dtype=np.complex128)
            for j, (a2, b2, f2) in enumerate(sub_ab):
                for i, (a1, b1, f1) in enumerate(sub_ab):
                    if a2 == b2:
                        val = U[a1, a2] * U[b1, a2]
                        if a1 != b1:
                            val *= np.sqrt(2.0)
                    else:
                        val = U[a1, a2] * U[b1, b2] + U[a1, b2] * U[b1, a2]
                        if a1 == b1:
                            val /= np.sqrt(2.0)
                    blk[i, j] = val
            U2[np.ix_(sub_idx, sub_idx)] = blk
        elif m1 < m2:
            U_a = U1_list[m1]
            U_b = U1_list[m2]
            sub_idx = [idx_of[(m1, m2, a, b)] for a in range(ns) for b in range(ns)]
            U2[np.ix_(sub_idx, sub_idx)] = np.kron(U_a, U_b)

    # Doublon projection matrix W (dim x ns): |a, a; r=0; Ky>
    # In momentum space, |a,a; r=0; Ky> = (1/sqrt(ly)) sum_{m1} |a, m1; a, m2>
    # For m1 == m2, |a,m1;a,m1> is our basis vector, weight = sqrt(1/ly)
    W = np.zeros((dim, ns), dtype=np.complex128)
    for m1 in range(ly):
        m2 = (m_K - m1) % ly
        if m1 == m2:
            for a in range(ns):
                W[idx_of[(m1, m2, a, a)], a] = 1.0 / np.sqrt(ly)
        elif m1 < m2:
            for a in range(ns):
                W[idx_of[(m1, m2, a, a)], a] = np.sqrt(2.0 / ly)
    # Verify W^dag W = I
    assert np.max(np.abs(W.conj().T @ W - np.eye(ns))) < 1e-13

    K_U = np.eye(dim, dtype=np.complex128) + (np.exp(1j * U_int) - 1.0) * (W @ W.conj().T)
    U_tot = U2 @ K_U
    # Check unitarity (strict for PBC in x; OBC drops boundary modes)
    # (compute_exact_two_photon_spectrum_ky uses pbc_x=False; unitary version is in twophoton_clean_and_spectrum.py)
    evals, evecs = np.linalg.eig(U_tot)
    E_vals = -np.angle(evals)
    doub_w = np.sum(np.abs(W.conj().T @ evecs) ** 2, axis=0)
    # Edge weight: both photons at |x| <= 2
    edge_flag = np.array([
        (abs(xs[a // 2]) <= 2 and abs(xs[b // 2]) <= 2) for (_, _, _, a, b) in basis
    ], dtype=float)
    edge_w = np.sum(edge_flag[:, None] * (np.abs(evecs) ** 2), axis=0)
    return E_vals, doub_w, edge_w


def lippmann_schwinger_heff(
    E: float,
    Ky: float,
    nx_half: int = 8,
    ly_k: int = 61,
    alpha0: float = 1.0 / 3.0,
    precomp: tuple | None = None,
) -> tuple[np.ndarray, float]:
    """Exact Hermitian ns x ns matrix H_eff(E, Ky) whose eigenvalues equal -(1/2) cot(U/2) at bound states.

    Returns (H_eff, min_gap_to_continuum).
    """
    if precomp is None:
        xs = x_coords(nx_half)
        ns = 2 * len(xs)
        ks = np.linspace(-np.pi, np.pi, ly_k, endpoint=False)
        diag_data = []
        for k1 in ks:
            k2 = Ky - k1
            U1, _ = build_U_ky(k1, nx_half=nx_half, alpha0=alpha0, pbc_x=False)
            U2, _ = build_U_ky(k2, nx_half=nx_half, alpha0=alpha0, pbc_x=False)
            w1, v1 = np.linalg.eig(U1)
            w2, v2 = np.linalg.eig(U2)
            E1 = -np.angle(w1)
            E2 = -np.angle(w2)
            # Matrix M[a, (al,be)] = v1[a, al] * v2[a, be]
            Esum = (E1[:, None] + E2[None, :]).ravel()
            M_ab = (v1[:, :, None] * v2[:, None, :]).reshape(ns, ns * ns)
            diag_data.append((Esum, M_ab))
    else:
        ns, ly_k, diag_data = precomp

    H = np.zeros((ns, ns), dtype=np.complex128)
    min_d = np.pi
    for Esum, M_ab in diag_data:
        diff = np.angle(np.exp(1j * (E - Esum)))
        dmin = float(np.min(np.abs(diff)))
        if dmin < min_d:
            min_d = dmin
        # Avoid exact pole division
        if dmin < 1e-6:
            return H, min_d
        cot_vals = 0.5 / np.tan(0.5 * diff)
        H += (M_ab * cot_vals[None, :]) @ M_ab.conj().T
    H /= ly_k
    H = 0.5 * (H + H.conj().T)
    return H, min_d


def verify_lippmann_schwinger() -> dict:
    """Verify exact Hermitian Lippmann-Schwinger bound states match full Sym^2 ED."""
    nx_h, ly, Ky, U_test = 3, 9, 0.0, np.pi
    E_ed, dw_ed, ew_ed = compute_exact_two_photon_spectrum_ky(Ky, nx_half=nx_h, ly=ly, U_int=U_test)
    # Pick the strongest bound state (highest doublon weight)
    idx_b = int(np.argmax(dw_ed))
    Eb = float(E_ed[idx_b])
    H, min_d = lippmann_schwinger_heff(Eb, Ky, nx_half=nx_h, ly_k=ly)
    target = -0.5 / np.tan(0.5 * U_test)  # 0.0 at U=pi
    evals_H = np.linalg.eigvalsh(H)
    closest = float(np.min(np.abs(evals_H - target)))
    # Also check an intermediate U = pi/2
    U2 = np.pi / 2.0
    E_ed2, dw_ed2, _ = compute_exact_two_photon_spectrum_ky(Ky, nx_half=nx_h, ly=ly, U_int=U2)
    idx_b2 = int(np.argmax(dw_ed2))
    Eb2 = float(E_ed2[idx_b2])
    H2, min_d2 = lippmann_schwinger_heff(Eb2, Ky, nx_half=nx_h, ly_k=ly)
    target2 = -0.5 / np.tan(0.5 * U2)
    closest2 = float(np.min(np.abs(np.linalg.eigvalsh(H2) - target2)))
    return {
        "U_pi_Eb": Eb,
        "U_pi_doub_w": float(dw_ed[idx_b]),
        "U_pi_edge_w": float(ew_ed[idx_b]),
        "U_pi_LS_residual": closest,
        "U_pi2_Eb": Eb2,
        "U_pi2_doub_w": float(dw_ed2[idx_b2]),
        "U_pi2_LS_residual": closest2,
    }


def compute_bound_edge_pair_dispersion() -> dict:
    """Compute exact two-photon bound-edge-pair Floquet band E_pair(K_y; U) via ED (Lx=9, Ly=11)."""
    print("\n=== 2D: Exact K_y-resolved two-photon bound-edge-pair spectrum (Lx=9, Ly=11) ===")
    ls_check = verify_lippmann_schwinger()
    print("  LS vs ED check:", ls_check)

    # Full Sym^2 ED at Lx=9 (nx_half=4), Ly=11 across all 11 K_y momenta (dim = 1,791)
    nx_h, ly = 4, 11
    Kys = [2.0 * np.pi * m / ly for m in range(ly)]
    # Shift to [-pi, pi)
    Kys_s = [float(np.angle(np.exp(1j * k))) for k in Kys]
    order = np.argsort(Kys_s)

    spec_out = {}
    for U_label, U_val in [("pi", np.pi), ("pi_2", np.pi / 2.0), ("pi_4", np.pi / 4.0)]:
        rows = []
        for m in order:
            Ky = Kys[m]
            E_vals, dw, ew = compute_exact_two_photon_spectrum_ky(Ky, nx_half=nx_h, ly=ly, U_int=U_val)
            # Find top 3 highest-doublon-weight eigenstates localized on the DW (edge_w > 0.7)
            sel = np.where((dw > 0.15) & (ew > 0.65))[0]
            sel = sel[np.argsort(-dw[sel])]
            top_states = [
                {"E": float(E_vals[j]), "doub_w": float(dw[j]), "edge_w": float(ew[j])}
                for j in sel[:6]
            ]
            # Also track max doublon weight overall (incl bulk doublons)
            jmax = int(np.argmax(dw))
            rows.append({
                "Ky": Kys_s[m],
                "max_doub_E": float(E_vals[jmax]),
                "max_doub_w": float(dw[jmax]),
                "max_doub_edge_w": float(ew[jmax]),
                "edge_bound_states": top_states,
            })
        spec_out[U_label] = rows
        n_eb = sum(len(r["edge_bound_states"]) for r in rows)
        max_d = max(r["max_doub_w"] for r in rows)
        print(f"  U={U_label:4s}: total edge-bound states (dw>0.15, ew>0.65) = {n_eb}, max dw = {max_d:.4f}")
        for r in rows[:3]:
            print(f"    Ky={r['Ky']:+.3f}: top edge bound={[(round(s['E'],3), round(s['doub_w'],3), round(s['edge_w'],3)) for s in r['edge_bound_states'][:2]]}")

    # Also compute dense thermodynamic-limit (ly_k=41) edge doublon gap-scan at Ky=0, U=pi via LS
    nx_h_ls = 6  # Lx=13, 2Lx=26
    xs_ls = x_coords(nx_h_ls)
    ns_ls = 2 * len(xs_ls)
    ly_k = 41
    ks = np.linspace(-np.pi, np.pi, ly_k, endpoint=False)
    diag_data = []
    edge_E_sum_gap_plus = []
    for k1 in ks:
        U1, _ = build_U_ky(k1, nx_half=nx_h_ls, pbc_x=False)
        U2, _ = build_U_ky(-k1, nx_half=nx_h_ls, pbc_x=False)
        w1, v1 = np.linalg.eig(U1)
        w2, v2 = np.linalg.eig(U2)
        E1 = -np.angle(w1)
        E2 = -np.angle(w2)
        Esum = (E1[:, None] + E2[None, :]).ravel()
        M_ab = (v1[:, :, None] * v2[:, None, :]).reshape(ns_ls, ns_ls * ns_ls)
        diag_data.append((Esum, M_ab))
    precomp = (ns_ls, ly_k, diag_data)

    # Scan E in [-pi, pi) for U=pi edge-localized bound states (eigenvectors supported on |x|<=2)
    # First identify exact two-photon continuum edges from precomp
    all_Esum = np.sort(np.concatenate([d[0] for d in diag_data]))
    all_Esum = np.unique(np.round(np.angle(np.exp(1j * all_Esum)), 4))
    # Find continuum gaps > 0.15 rad
    diffs = np.diff(np.append(all_Esum, all_Esum[0] + 2 * np.pi))
    gap_windows = []
    for i, df in enumerate(diffs):
        if df > 0.15:
            a = float(all_Esum[i])
            b = float(all_Esum[i] + df)
            gap_windows.append((a, b, float(df)))
    # Also scan right inside gaps for zeros of eigenvalues of H_eff(E, Ky=0)
    bound_roots_pi = []
    edge_mask_ns = np.repeat(np.abs(xs_ls) <= 2, 2)
    for a, b, df in gap_windows:
        Es_g = np.linspace(a + 0.01, b - 0.01, 41)
        prev_ev = None
        prev_E = None
        for E_c in Es_g:
            H, md = lippmann_schwinger_heff(E_c, 0.0, precomp=precomp)
            if md < 0.005:
                prev_ev = None
                continue
            ev, evec = np.linalg.eigh(H)
            if prev_ev is not None:
                for j in range(len(ev)):
                    if prev_ev[j] * ev[j] < 0 and abs(ev[j] - prev_ev[j]) < 50.0:
                        # Linear interpolate root
                        Er = float(prev_E - prev_ev[j] * (E_c - prev_E) / (ev[j] - prev_ev[j]))
                        Ew = float(np.sum(np.abs(evec[edge_mask_ns, j]) ** 2))
                        bound_roots_pi.append({
                            "E": float(np.angle(np.exp(1j * Er))),
                            "edge_weight_on_doublon": Ew,
                            "gap": [round(a, 3), round(b, 3)],
                        })
            prev_ev = ev
            prev_E = E_c
    print(f"  Thermodynamic-limit LS (ly_k={ly_k}, Lx=13) at Ky=0: {len(gap_windows)} continuum gaps, {len(bound_roots_pi)} U=pi bound roots")
    for br in bound_roots_pi[:8]:
        print("   ", br)

    # Also compute exact bound-edge-pair group velocity v_pair(K_y) at U=pi near K_y=0 using LS
    # Check two-photon continuum in (1.5, 2.0) or wherever edge doublon sits, via ED at K_y = 0 and 0.2
    U_ed0 = compute_exact_two_photon_spectrum_ky(0.0, nx_half=4, ly=15, U_int=np.pi)
    U_ed1 = compute_exact_two_photon_spectrum_ky(2 * np.pi / 15, nx_half=4, ly=15, U_int=np.pi)
    # Find edge-bound states at K_y=0
    sel0 = np.where((U_ed0[1] > 0.35) & (U_ed0[2] > 0.7))[0]
    sel1 = np.where((U_ed1[1] > 0.35) & (U_ed1[2] > 0.7))[0]
    eb0 = sorted([(round(float(U_ed0[0][j]), 4), round(float(U_ed0[1][j]), 3)) for j in sel0])
    eb1 = sorted([(round(float(U_ed1[0][j]), 4), round(float(U_ed1[1][j]), 3)) for j in sel1])
    print(f"  Lx=9, Ly=15, U=pi edge doublons (dw>0.35, ew>0.7) at Ky=0: {eb0[:8]}")
    print(f"  Lx=9, Ly=15, U=pi edge doublons at Ky=2pi/15={2*np.pi/15:.4f}: {eb1[:8]}")

    return {
        "ls_vs_ed_check": ls_check,
        "ed_Lx9_Ly11": spec_out,
        "ls_Ky0_Upi_gaps": gap_windows,
        "ls_Ky0_Upi_bound_roots": bound_roots_pi,
        "ed_Lx9_Ly15_Ky0_Upi": eb0,
        "ed_Lx9_Ly15_Ky1_Upi": eb1,
    }


def main():
    t0 = time.time()
    out = {}

    # 2A: Exact self-check vs Fock Sym^2
    print("=== 2A: Exact Sym^2 matrix vs explicit Fock basis check ===")
    chk = verify_sym2_matrix_vs_fock()
    out["2A_checks"] = chk
    print(" ", chk)

    # Lattice for real-space 2-photon dynamics:
    # Lx = 15 (nx_half = 7), Ly = 35 -> M = 2 * 15 * 35 = 1,050 single-particle modes,
    # dim(Sym^2) = M*(M+1)/2 = 551,775 two-boson states
    # Check size: Lx = 15, Ly = 45 -> M = 1,350, dim(Sym^2) = 911,925 Psi is 1350x1350 complex128 = 29 MB
    nx_h, ly, T = 7, 45, 42
    U_h, xs, ys = build_U_sparse_2d(nx_h, ly, alpha0=1.0 / 3.0, gamma_x=0.0, gamma_y=0.0, pbc_x=False, pbc_y=True)
    nx = len(xs)
    M = U_h.shape[0]
    dim_sym2 = M * (M + 1) // 2
    print(f"\n=== Real-space 2-photon lattice: Lx={nx}, Ly={ly}, M={M}, dim(Sym^2)={dim_sym2:,}, T={T} ===")
    out["setup"] = {"Lx": nx, "Ly": ly, "M": M, "dim_sym2": dim_sym2, "T": T}

    U_vals = [0.0, np.pi / 4, np.pi / 2, 3 * np.pi / 4, np.pi, -np.pi / 4, -np.pi / 2]
    data_store = {}

    # 2B-i: Same gap+ chiral edge wavepacket (sigma_y = 1.5 and sigma_y = 3.0)
    out["2B_same_edge_wp"] = {}
    for sig in [1.5, 3.0]:
        print(f"\n=== 2B-i: Two identical photons in gap+ edge wavepacket (sigma_y={sig}) ===")
        pr, _, _, _ = build_exact_band_edge_wavepacket(nx_h, ly, ky0=0.0, sigma_y=sig, y0=12.0, target_E=GAP_PLUS_E0)
        phi0 = project_even_sublattice(pr, xs, ys).ravel()
        Psi0 = np.outer(phi0, phi0)
        ref = evolve_two_photon(Psi0, U_h, nx, ly, xs, ys, U_int=0.0, T=T, y0_init=12.0, record_every=1, store_final_g2=True)
        ref_snaps = ref["snapshots"]
        rows = [ref["summary"]]
        tag0 = f"wp_s{str(sig).replace('.','d')}_U0"
        data_store[f"{tag0}_ts"] = ref["ts"]
        for k in ["P_edge1", "P_doub_bin", "P_doub_site", "y_cm", "y_doub", "y_std", "mean_abs_dy", "g2_zero_edge", "P_ee", "P_eb", "P_bb"]:
            data_store[f"{tag0}_{k}"] = ref["hist"][k]
        data_store[f"{tag0}_G2_yy"] = ref["final_g2"].astype(np.float32)
        data_store[f"{tag0}_P_rel"] = ref["final_P_rel"].astype(np.float32)
        data_store[f"{tag0}_p1_xy"] = ref["final_p1_xy"].astype(np.float32)
        data_store["rel_idx"] = ref["rel_idx"]
        print(
            f"  U={0.0:+6.3f}: P_edge1={ref['summary']['P_edge1_final']:.4f}, P_ee={ref['summary']['P_ee_final']:.4f}, "
            f"P_eb={ref['summary']['P_eb_final']:.4f}, P_doub={ref['summary']['P_doub_bin_final']:.4f} "
            f"(init={ref['summary']['P_doub_bin_init']:.4f}), v={ref['summary']['v_mean']:+.4f}, "
            f"std={ref['summary']['y_std_final']:.3f}, <|dy|>={ref['summary']['mean_abs_dy_final']:.3f}, "
            f"g2(0)_edge={ref['summary']['g2_zero_edge_final']:.3f}"
        )
        for Uv in U_vals[1:]:
            r = evolve_two_photon(Psi0, U_h, nx, ly, xs, ys, U_int=Uv, T=T, y0_init=12.0, Psi_ref_hist=ref_snaps, record_every=1, store_final_g2=(abs(Uv - np.pi) < 1e-6 or abs(Uv - np.pi/2) < 1e-6))
            s = r["summary"]
            rows.append(s)
            if abs(Uv - np.pi) < 1e-6 or abs(Uv - np.pi / 2) < 1e-6:
                ul = "Upi" if abs(Uv - np.pi) < 1e-6 else "Upi2"
                tg = f"wp_s{str(sig).replace('.','d')}_{ul}"
                for k in ["P_edge1", "P_doub_bin", "P_doub_site", "y_cm", "y_doub", "y_std", "mean_abs_dy", "g2_zero_edge", "overlap_U0", "P_ee", "P_eb", "P_bb"]:
                    data_store[f"{tg}_{k}"] = r["hist"][k]
                data_store[f"{tg}_G2_yy"] = r["final_g2"].astype(np.float32)
                data_store[f"{tg}_P_rel"] = r["final_P_rel"].astype(np.float32)
                data_store[f"{tg}_p1_xy"] = r["final_p1_xy"].astype(np.float32)
            print(
                f"  U={Uv:+6.3f}: P_edge1={s['P_edge1_final']:.4f}, P_ee={s['P_ee_final']:.4f}, "
                f"P_eb={s['P_eb_final']:.4f}, P_doub={s['P_doub_bin_final']:.4f}, "
                f"v={s['v_mean']:+.4f} (v_d={s['v_doub_mean']:+.4f}), std={s['y_std_final']:.3f}, "
                f"<|dy|>={s['mean_abs_dy_final']:.3f}, g2(0)_e={s['g2_zero_edge_final']:.3f}, ov0={s['overlap_U0_final']:.4f}"
            )
        out["2B_same_edge_wp"][f"sigma_{sig}"] = rows

    # 2B-ii: Two photons injected at the SAME single edge site (0, 0) in (|0>+i|1>)/sqrt(2) AND pure |0>
    print("\n=== 2B-ii: Two photons injected at SAME site (0, 0) (Lin-Yi-Xue 2023 input) ===")
    out["2B_local_site"] = {}
    ix0 = int(np.where(xs == 0)[0][0])
    iy0 = int(np.where(ys == 0)[0][0])
    for coin_lbl, cvec in [("plus_i", np.array([1.0, 1j]) / np.sqrt(2.0)), ("pure_0", np.array([1.0, 0.0]))]:
        phi_s = np.zeros((nx, ly, 2), dtype=np.complex128)
        phi_s[ix0, iy0, :] = cvec
        Psi0 = np.outer(phi_s.ravel(), phi_s.ravel())
        ref = evolve_two_photon(Psi0, U_h, nx, ly, xs, ys, U_int=0.0, T=32, y0_init=0.0, record_every=1, store_final_g2=True)
        rows = [ref["summary"]]
        tg0 = f"loc_{coin_lbl}_U0"
        data_store[f"{tg0}_ts"] = ref["ts"]
        for k in ["P_edge1", "P_doub_bin", "P_doub_site", "y_cm", "y_std", "mean_abs_dy", "g2_zero_edge", "P_ee", "P_eb", "P_bb"]:
            data_store[f"{tg0}_{k}"] = ref["hist"][k]
        data_store[f"{tg0}_G2_yy"] = ref["final_g2"].astype(np.float32)
        data_store[f"{tg0}_P_rel"] = ref["final_P_rel"].astype(np.float32)
        data_store[f"{tg0}_p1_xy"] = ref["final_p1_xy"].astype(np.float32)
        print(
            f"  [{coin_lbl}] U={0.0:+6.3f}: P_edge1={ref['summary']['P_edge1_final']:.4f}, P_ee={ref['summary']['P_ee_final']:.4f}, "
            f"P_eb={ref['summary']['P_eb_final']:.4f}, P_bb={ref['summary']['P_bb_final']:.4f}, "
            f"P_doub={ref['summary']['P_doub_bin_final']:.4f}, P_doub_s={ref['summary']['P_doub_site_final']:.4f}, "
            f"P-={ref['summary']['P_neg_final']:.3f}, P+={ref['summary']['P_pos_final']:.3f}, "
            f"<|dy|>={ref['summary']['mean_abs_dy_final']:.3f}, g2(0)_e={ref['summary']['g2_zero_edge_final']:.3f}"
        )
        for Uv in U_vals[1:]:
            r = evolve_two_photon(Psi0, U_h, nx, ly, xs, ys, U_int=Uv, T=32, y0_init=0.0, Psi_ref_hist=ref["snapshots"], record_every=1, store_final_g2=(abs(Uv - np.pi) < 1e-6 or abs(Uv - np.pi/2) < 1e-6))
            s = r["summary"]
            rows.append(s)
            if abs(Uv - np.pi) < 1e-6 or abs(Uv - np.pi / 2) < 1e-6:
                ul = "Upi" if abs(Uv - np.pi) < 1e-6 else "Upi2"
                tg = f"loc_{coin_lbl}_{ul}"
                for k in ["P_edge1", "P_doub_bin", "P_doub_site", "y_cm", "y_std", "mean_abs_dy", "g2_zero_edge", "overlap_U0", "P_ee", "P_eb", "P_bb"]:
                    data_store[f"{tg}_{k}"] = r["hist"][k]
                data_store[f"{tg}_G2_yy"] = r["final_g2"].astype(np.float32)
                data_store[f"{tg}_P_rel"] = r["final_P_rel"].astype(np.float32)
                data_store[f"{tg}_p1_xy"] = r["final_p1_xy"].astype(np.float32)
            print(
                f"  [{coin_lbl}] U={Uv:+6.3f}: P_edge1={s['P_edge1_final']:.4f}, P_ee={s['P_ee_final']:.4f}, "
                f"P_eb={s['P_eb_final']:.4f}, P_bb={s['P_bb_final']:.4f}, "
                f"P_doub={s['P_doub_bin_final']:.4f}, P_doub_s={s['P_doub_site_final']:.4f}, "
                f"P-={s['P_neg_final']:.3f}, P+={s['P_pos_final']:.3f}, "
                f"<|dy|>={s['mean_abs_dy_final']:.3f}, g2(0)_e={s['g2_zero_edge_final']:.3f}, ov0={s['overlap_U0_final']:.4f}"
            )
        out["2B_local_site"][coin_lbl] = rows

    # 2B-iii: Head-on collision of 1 gap+ photon (-y) + 1 gap- photon (+y)
    print("\n=== 2B-iii: Head-on two-photon collision (gap+ at y0=+8 vs gap- at y0=-8, sigma=2.0, T=40) ===")
    p1r, _, _, _ = build_exact_band_edge_wavepacket(nx_h, ly, ky0=0.0, sigma_y=2.0, y0=+8.0, target_E=GAP_PLUS_E0)
    p2r, _, _, _ = build_exact_band_edge_wavepacket(nx_h, ly, ky0=0.0, sigma_y=2.0, y0=-8.0, target_E=GAP_MINUS_E0)
    p1 = project_even_sublattice(p1r, xs, ys).ravel()
    p2 = project_even_sublattice(p2r, xs, ys).ravel()
    Psi_ho = np.outer(p1, p2) + np.outer(p2, p1)
    Psi_ho /= np.linalg.norm(Psi_ho)
    ref_ho = evolve_two_photon(Psi_ho, U_h, nx, ly, xs, ys, U_int=0.0, T=40, y0_init=0.0, record_every=1, store_final_g2=True)
    rows_ho = [ref_ho["summary"]]
    data_store["ho_U0_G2_yy"] = ref_ho["final_g2"].astype(np.float32)
    data_store["ho_U0_P_rel"] = ref_ho["final_P_rel"].astype(np.float32)
    print(f"  Head-on U=0: P_edge1={ref_ho['summary']['P_edge1_final']:.4f}, P_ee={ref_ho['summary']['P_ee_final']:.4f}, P_eb={ref_ho['summary']['P_eb_final']:.4f}, P_doub_max={ref_ho['summary']['P_doub_bin_max']:.4f}")
    for Uv in [np.pi / 4, np.pi / 2, np.pi, -np.pi / 2]:
        r = evolve_two_photon(Psi_ho, U_h, nx, ly, xs, ys, U_int=Uv, T=40, y0_init=0.0, Psi_ref_hist=ref_ho["snapshots"], record_every=1, store_final_g2=(abs(Uv - np.pi) < 1e-6))
        s = r["summary"]
        rows_ho.append(s)
        if abs(Uv - np.pi) < 1e-6:
            data_store["ho_Upi_G2_yy"] = r["final_g2"].astype(np.float32)
            data_store["ho_Upi_P_rel"] = r["final_P_rel"].astype(np.float32)
        print(
            f"  Head-on U={Uv:+6.3f}: P_edge1={s['P_edge1_final']:.4f}, P_ee={s['P_ee_final']:.4f}, "
            f"P_eb={s['P_eb_final']:.4f}, P_bb={s['P_bb_final']:.4f}, "
            f"P_doub_max={s['P_doub_bin_max']:.4f}, ov0={s['overlap_U0_final']:.4f}"
        )
    out["2B_headon_collision"] = rows_ho

    # 2C: Lossy non-Hermitian two-photon walk (gx=gy=0.1, passive M_j')
    print("\n=== 2C: Non-Hermitian passive-loss two-photon walk (gx=gy=0.1, T=32) ===")
    U_nh, _, _ = build_U_sparse_2d(nx_h, ly, alpha0=1.0 / 3.0, gamma_x=0.1, gamma_y=0.1, pbc_x=False, pbc_y=True, passive=True)
    out["2C_nonhermitian_passive"] = {}
    # (i) Local site (0, 0) (|0>+i|1>)/sqrt(2) (exact Lin-Yi-Xue 2023 Fig. 4f two-photon)
    phi_s = np.zeros((nx, ly, 2), dtype=np.complex128)
    phi_s[ix0, iy0, 0] = 1.0 / np.sqrt(2.0)
    phi_s[ix0, iy0, 1] = 1j / np.sqrt(2.0)
    Psi_loc = np.outer(phi_s.ravel(), phi_s.ravel())
    # (ii) Same gap+ edge wavepacket (sigma=1.5)
    pr_nh, _, _, _ = build_exact_band_edge_wavepacket(nx_h, ly, ky0=0.0, sigma_y=1.5, y0=12.0, target_E=GAP_PLUS_E0)
    phi_nh = project_even_sublattice(pr_nh, xs, ys).ravel()
    Psi_wp_nh = np.outer(phi_nh, phi_nh)

    for lbl, Psi_i, y0i in [("local_00", Psi_loc, 0.0), ("gap_plus_s1d5", Psi_wp_nh, 12.0)]:
        ref_n = evolve_two_photon(Psi_i, U_nh, nx, ly, xs, ys, U_int=0.0, T=32, y0_init=y0i, record_every=1)
        rows_n = [ref_n["summary"]]
        print(
            f"  NH [{lbl}] U={0.0:+5.2f}: S2={ref_n['summary']['S2_final']:.3e}, P_edge1={ref_n['summary']['P_edge1_final']:.4f}, "
            f"P-={ref_n['summary']['P_neg_final']:.3f}, P+={ref_n['summary']['P_pos_final']:.3f}, "
            f"P_doub={ref_n['summary']['P_doub_bin_final']:.4f}, v={ref_n['summary']['v_mean']:+.4f}"
        )
        for Uv in [np.pi / 2, np.pi]:
            r = evolve_two_photon(Psi_i, U_nh, nx, ly, xs, ys, U_int=Uv, T=32, y0_init=y0i, Psi_ref_hist=ref_n["snapshots"], record_every=1)
            s = r["summary"]
            rows_n.append(s)
            print(
                f"  NH [{lbl}] U={Uv:+5.2f}: S2={s['S2_final']:.3e} (ratio={s['S2_final']/ref_n['summary']['S2_final']:.4f}), "
                f"P_edge1={s['P_edge1_final']:.4f}, P-={s['P_neg_final']:.3f}, P+={s['P_pos_final']:.3f}, "
                f"P_doub={s['P_doub_bin_final']:.4f}, v={s['v_mean']:+.4f}, ov0={s['overlap_U0_final']:.4f}"
            )
        out["2C_nonhermitian_passive"][lbl] = rows_n

    # 2E: Cross-polarization site-wise interaction & finite-size convergence check
    print("\n=== 2E-i: Site-wise cross-polarization U (local_00, U=pi, T=32) ===")
    r_xp = evolve_two_photon(Psi_loc, U_h, nx, ly, xs, ys, U_int=np.pi, T=32, y0_init=0.0, cross_pol=True)
    out["2E_cross_pol_local_Upi"] = r_xp["summary"]
    print(f"  cross-pol U=pi: P_edge1={r_xp['summary']['P_edge1_final']:.4f}, P_ee={r_xp['summary']['P_ee_final']:.4f}, P_doub_bin={r_xp['summary']['P_doub_bin_final']:.4f}, P_doub_site={r_xp['summary']['P_doub_site_final']:.4f}")

    print("\n=== 2E-ii: Finite-size convergence (Lx=11,Ly=35 vs Lx=15,Ly=45 vs Lx=19,Ly=51; gap+ s=1.5, U=pi, T=32) ===")
    conv = []
    for (nxh_c, ly_c) in [(5, 35), (7, 45), (9, 51)]:
        Uc, xsc, ysc = build_U_sparse_2d(nxh_c, ly_c, alpha0=1.0 / 3.0, pbc_x=False, pbc_y=True)
        prc, _, _, _ = build_exact_band_edge_wavepacket(nxh_c, ly_c, ky0=0.0, sigma_y=1.5, y0=10.0, target_E=GAP_PLUS_E0)
        phc = project_even_sublattice(prc, xsc, ysc).ravel()
        Psic = np.outer(phc, phc)
        rc = evolve_two_photon(Psic, Uc, len(xsc), ly_c, xsc, ysc, U_int=np.pi, T=32, y0_init=10.0)
        s = rc["summary"]
        s["Lx"] = len(xsc)
        s["Ly"] = ly_c
        s["dim_sym2"] = Uc.shape[0] * (Uc.shape[0] + 1) // 2
        conv.append(s)
        print(f"  ({len(xsc)}x{ly_c}, dim={s['dim_sym2']:,}): P_edge1={s['P_edge1_final']:.6f}, P_doub={s['P_doub_bin_final']:.6f}, v={s['v_mean']:+.6f}")
    out["2E_convergence"] = conv

    # 2D: Exact K_y-resolved two-photon bound-edge-pair spectrum
    out["2D_bound_state_spectrum"] = compute_bound_edge_pair_dispersion()

    out["elapsed_sec"] = round(time.time() - t0, 2)
    with open(DATA_DIR / "twophoton_results.json", "w") as f:
        json.dump(out, f, indent=2)
    np.savez_compressed(DATA_DIR / "twophoton_data.npz", **data_store)
    print(f"\nSaved twophoton_results.json and twophoton_data.npz in {out['elapsed_sec']:.2f}s")


if __name__ == "__main__":
    main()
