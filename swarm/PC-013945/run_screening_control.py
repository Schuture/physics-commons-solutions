"""Hold the screening table fixed while refining the n=12 single contour.

The main scan in run_coulomb_grid.py uses the original dense eigensolver
and its automatic q range. Here the range comes from the 80-point sector.
For each screening grid, build Pi once. Project directly to the odd basis
on a 60 degree arc, and apply the operator in separated momentum/frequency
form. Check all three eigenvalues against the dense solver at the shared grid.
"""
from __future__ import annotations

import json
import os

for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[var] = "1"

import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.sparse.linalg import LinearOperator, eigsh

from audit import BASE, read, values
from gap_solver import compute_rpa_polarization_grid
from run_coulomb_grid import N, contour
from swmc_model import E2_OVER_4PI_EPS0, KB_MEV

T_K, CUT_EV, GATE_NM, EPS = 0.10, 0.025, 30.0, 5.0
NU = np.r_[0., np.geomspace(1e-5, 2.2 * CUT_EV, 14)]
OUT = BASE / "screening_control.json"


def polarization(h, qmax, kmax, nk, nr):
    q = np.linspace(0., qmax, nr)
    angle = np.arange(6) * (np.pi / 18)
    pts = (q[:, None] * np.exp(1j * angle)).ravel()
    pi = compute_rpa_polarization_grid(
        N, h["u"], h["mu"], np.c_[pts.real, pts.imag], NU,
        k_max=kmax, nk=nk, tau=-1, temp_k=max(T_K, 1.))
    pi = pi.T.reshape(nr, 6, len(NU))
    return RegularGridInterpolator((q, np.r_[angle, np.pi / 3]),
                                   np.concatenate((pi, pi[:, :1]), axis=1))


def orbit_kernel(pfs, pi):
    """One representative per 6-fold orbit, with no parity redundancy."""
    na = pfs["M_sec"] // 2
    reps = np.arange(na)
    rotated = reps[None, :] + 2 * na * np.arange(3)[:, None]
    inv = pfs["inv_idx"]
    copies = np.stack((rotated, inv[rotated]))
    if not np.array_equal(np.sort(copies.ravel()), np.arange(pfs["N_k"])):
        raise ValueError("expected one centered contour")
    k = pfs["kx"] + 1j * pfs["ky"]
    dq = k[reps, None] - k[None, :]
    q = abs(dq)
    theta = np.mod(np.angle(dq), np.pi / 3)
    table = pi((q, theta))
    prefactor = 2 * np.pi * E2_OVER_4PI_EPS0 / EPS
    v = prefactor * np.where(q > 1e-8, np.tanh(GATE_NM*q) / np.maximum(q, 1e-8), GATE_NM)
    w = 1 / (1 / v[:, :, None] + table)
    u = pfs["u"]
    f = (u[reps].conj() @ u.T) * (u[inv[reps]].conj() @ u[inv].T)
    raw = -w * f[:, :, None]
    # Sum K(k,R^s k') - K(k,-R^s k') with character exp(2 pi i m s/3).
    # Odd extension supplies the two signs directly, so there is no 1/2.
    odd = raw[:, copies[0]] - raw[:, copies[1]]
    blocks = []
    for m in (0, 1, -1):
        phase = np.exp(2j * np.pi * m * np.arange(3) / 3)
        a = np.einsum("isjv,s->vij", odd, phase)
        err = np.max(abs(a - a.conj().swapaxes(1, 2)))
        if err > 1e-8:
            raise ValueError(f"loss of Hermiticity: {err}")
        blocks.append(np.ascontiguousarray((a + a.conj().swapaxes(1, 2)) / 2))
    return blocks


def frequency_weights(pfs, nw):
    na = pfs["M_sec"] // 2
    t = T_K * KB_MEV / 1000
    start = 12 * np.pi * t
    x, wx = np.polynomial.legendre.leggauss(nw - 6)
    span = np.log(CUT_EV / start)
    high = start * np.exp((x + 1) * span / 2)
    freq = np.r_[(2*np.arange(6) + 1)*np.pi*t, high]
    wt = np.r_[np.full(6, t), high * wx * span / (4*np.pi)]
    # B[v,i,j] = total linear interpolation weight of W(NU[v]) in
    # W(|omega_i-omega_j|)+W(omega_i+omega_j). All transfers are in range.
    delta = abs(freq[:, None] - freq[None, :])
    sigma = freq[:, None] + freq[None, :]
    b = np.array([np.interp(delta, NU, unit) + np.interp(sigma, NU, unit)
                  for unit in np.eye(len(NU))])
    weight = (pfs["dw"][:na, None] * np.pi * freq * wt
              / (freq**2 + pfs["eta"][:na, None]**2))
    return np.sqrt(weight), b


def solve(pfs, blocks, nw):
    root, b = frequency_weights(pfs, nw)
    dim = root.size
    rng = np.random.default_rng(2026)
    initial = rng.normal(size=dim) + 1j * rng.normal(size=dim)
    lambdas, residuals = [], []
    for a in blocks:
        def matvec(x):
            # For each transfer node v, apply A[v] X B[v]^T, then sum over v.
            weighted = x.reshape(root.shape) * root
            result = (a @ weighted @ b).sum(axis=0)
            return (root * result).ravel()

        op = LinearOperator((dim, dim), matvec=matvec, dtype=np.complex128)
        eig, vec = eigsh(op, k=1, which="LA", v0=initial, tol=1e-10)
        residual = float(np.linalg.norm(matvec(vec[:, 0]) - eig[0]*vec[:, 0]))
        if residual > 1e-8:
            raise ValueError(f"eigenpair residual {residual}")
        lambdas.append(float(eig[0]))
        residuals.append(residual)
    return dict(zip(("m0", "m1", "m-1"), lambdas), max_residual=max(residuals))


def main():
    dense = read("coulomb_grid.json")
    ref = next(row for row in dense["contour_scan"] if row["n_wedge"] == 80)
    damped = dense["hartree"]["damped"]
    h = {"u": np.array(damped["u_eV"]), "mu": damped["mu_eV"]}
    meshes = {n: contour(h, n) for n in (24, 80, 160, 320)}
    kmax = max(0.68, max(meshes[80]["k_mag"]) + 0.15)
    qmax = 1.02 * 2 * max(meshes[80]["k_mag"]) + 0.0001
    out = {"n": N, "hartree": "damped in coulomb_grid.json", "temp_K": T_K,
           "cutoff_meV": CUT_EV * 1000, "gate_nm": GATE_NM, "eps_r": EPS,
           "q_max_nm_inv": float(qmax), "k_max_pol_nm_inv": float(kmax),
           "transfer_nodes_eV": NU.tolist(), "results": []}
    for nk, nr in ((41, 18), (61, 18), (41, 35)):
        pi = polarization(h, qmax, kmax, nk, nr)
        for n, pfs in meshes.items():
            if n > 80 and (nk, nr) != (41, 18):
                continue
            blocks = orbit_kernel(pfs, pi)
            for nw in ((20, 28) if (nk, nr) == (41, 18) and n <= 80 else (20,)):
                row = dict(n_wedge=n, n_omega=nw, nk_pol=nk, nq_r=nr, **solve(pfs, blocks, nw))
                print(row, flush=True)
                if (nk, nr, n, nw) == (41, 18, 80, 20):
                    err = max(abs(x-y) for x, y in zip(values(row), values(ref, "lambda")))
                    if err > 1e-7:
                        raise ValueError(f"odd basis vs dense discrepancy {err}")
                    out["max_dense_difference_nwedge80"] = err
                out["results"].append(row)
    OUT.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
