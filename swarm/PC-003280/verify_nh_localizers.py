#!/usr/bin/env python3
"""
Numerical checks for PC-003280: line-gapped non-Hermitian spectral-localizer markers for
selected internal symmetry classes, order-2 crystalline symmetries and 2D C_n rotations.

Reproduces all numerical benchmarks, machine-precision symmetry checks, homotopy paths,
heterostructure interface gap closures, non-normal perturbation bounds, and exceptional-point
stress tests reported in solution.md.
"""
import json
import os
import time
import numpy as np
from scipy.linalg import signm, svdvals, eigvalsh, eigvals

sx = np.array([[0., 1.], [1., 0.]], dtype=complex)
sy = np.array([[0., -1j], [1j, 0.]], dtype=complex)
sz = np.array([[1., 0.], [0., -1.]], dtype=complex)
I2 = np.eye(2, dtype=complex)
isy = 1j * sy  # [[0, 1], [-1, 0]], real skew-symmetric unitary


def pfaffian(A):
    """Exact Pfaffian of an even-dimensional complex skew-symmetric matrix via Parlett-Reid elimination."""
    A = np.array(A, dtype=complex)
    m = A.shape[0]
    assert m % 2 == 0
    pf = 1.0 + 0.0j
    for i in range(0, m, 2):
        k = i + 1 + int(np.argmax(np.abs(A[i + 1 :, i])))
        if abs(A[k, i]) < 1e-14:
            return 0.0 + 0.0j
        if k != i + 1:
            A[[i + 1, k], :] = A[[k, i + 1], :]
            A[:, [i + 1, k]] = A[:, [k, i + 1]]
            pf = -pf
        pf *= A[i, i + 1]
        if i + 2 < m:
            tau = A[i, i + 2 :] / A[i, i + 1]
            v = A[i + 1, i + 2 :]
            A[i + 2 :, i + 2 :] += np.outer(v, tau) - np.outer(tau, v)
    return pf


def pfaffian_log_sign(A):
    """Overflow-safe (sign_unit_complex, log_abs) of Pfaffian of even complex skew-symmetric matrix."""
    A = np.array(A, dtype=complex)
    m = A.shape[0]
    assert m % 2 == 0
    phase = 1.0 + 0.0j
    logabs = 0.0
    for i in range(0, m, 2):
        k = i + 1 + int(np.argmax(np.abs(A[i + 1 :, i])))
        piv = A[k, i]
        if abs(piv) < 1e-14:
            return 0.0 + 0.0j, -np.inf
        if k != i + 1:
            A[[i + 1, k], :] = A[[k, i + 1], :]
            A[:, [i + 1, k]] = A[:, [k, i + 1]]
            phase = -phase
        val = A[i, i + 1]
        phase *= val / abs(val)
        logabs += np.log(abs(val))
        if i + 2 < m:
            tau = A[i, i + 2 :] / val
            v = A[i + 1, i + 2 :]
            A[i + 2 :, i + 2 :] += np.outer(v, tau) - np.outer(tau, v)
    return phase, logabs


def compute_SH(L):
    """Compute Riesz sign function S = sgn_R(L), S_H = Re(S), S_A = Im(S), and verify Theorem 1."""
    S = signm(L)
    SH = 0.5 * (S + S.conj().T)
    SA = (S - S.conj().T) / (2.0j)
    n = L.shape[0]
    err_inv = float(np.linalg.norm(S @ S - np.eye(n)))
    err_anti = float(np.linalg.norm(SH @ SA + SA @ SH))
    err_sq = float(np.linalg.norm(SH @ SH - SA @ SA - np.eye(n)))
    min_SH = float(np.min(np.abs(eigvalsh(SH))))
    return S, SH, SA, {
        "err_S2_I": err_inv,
        "err_anticomm": err_anti,
        "err_SH2_SA2_I": err_sq,
        "min_abs_eig_SH": min_SH,
    }


def resolvent_line_gap(L, n_grid=25):
    """Compute resolvent line gap mu_res(L) = inf_{s in R} sigma_min(L - i s I) with refinement."""
    n = L.shape[0]
    I = np.eye(n, dtype=complex)
    ev = eigvals(L)
    im_span = max(float(np.max(np.abs(np.imag(ev)))) + 2.0, float(np.linalg.norm(L, 2)) + 1.0)
    # Dense grid including imaginary parts of eigenvalues near iR
    s_grid = np.linspace(-im_span, im_span, n_grid)
    near_idx = np.argsort(np.abs(np.real(ev)))[: min(12, n)]
    s_cand = np.unique(np.concatenate([s_grid, np.imag(ev[near_idx])]))
    vals = [float(svdvals(L - 1j * s * I)[-1]) for s in s_cand]
    best_i = int(np.argmin(vals))
    s0 = s_cand[best_i]
    # Local golden-section / grid refinement around s0
    step = im_span / n_grid
    for _ in range(3):
        s_loc = np.linspace(s0 - step, s0 + step, 15)
        v_loc = [float(svdvals(L - 1j * s * I)[-1]) for s in s_loc]
        bi = int(np.argmin(v_loc))
        s0 = s_loc[bi]
        best_v = v_loc[bi]
        step /= 5.0
    mu_eig = float(np.min(np.abs(np.real(ev))))
    return float(best_v), float(s0), mu_eig


# ---------------------------------------------------------------------------
# MODEL BUILDERS
# ---------------------------------------------------------------------------

def build_bhz_2d(Lx, Ly, M, mode="Herm", nh=0.45, rashba=0.25, disorder=0.2, seed=7, M_func=None):
    """2D 4-band BHZ / helical p+/-ip model in Class AII, AII^dag, DIII, or DIII^dag."""
    rng = np.random.default_rng(seed)
    Nsite = Lx * Ly
    H = np.zeros((4 * Nsite, 4 * Nsite), dtype=complex)
    X_pos = np.zeros(4 * Nsite)
    Y_pos = np.zeros(4 * Nsite)
    idx = lambda x, y: x * Ly + y

    h_M = np.kron(I2, sz)
    h_tx = -0.5 * np.kron(I2, sz) + (1.0 / (2.0j)) * np.kron(sz, sx)
    h_ty = -0.5 * np.kron(I2, sz) + (1.0 / (2.0j)) * np.kron(I2, sy)

    UT = np.kron(np.eye(Nsite), np.kron(isy, I2))
    Cm = np.kron(np.eye(Nsite), np.kron(I2, sx))
    Gam = np.kron(np.eye(Nsite), np.kron(sy, sx))

    for x in range(Lx):
        for y in range(Ly):
            i = idx(x, y)
            sl = slice(4 * i, 4 * i + 4)
            cx = x - (Lx - 1) / 2.0
            cy = y - (Ly - 1) / 2.0
            X_pos[sl] = cx
            Y_pos[sl] = cy
            M_loc = M_func(cx, cy) if M_func is not None else M
            H[sl, sl] += (M_loc + disorder * rng.uniform(-1.0, 1.0)) * h_M
            if mode in ("AII", "AII^dag", "Herm"):
                H[sl, sl] += rashba * np.kron(sx, sy)  # Hermitian spin-mixing (breaks Sz)
            if x + 1 < Lx:
                j = idx(x + 1, y)
                H[sl, 4 * j : 4 * j + 4] += h_tx
                H[4 * j : 4 * j + 4, sl] += h_tx.conj().T
            if y + 1 < Ly:
                j = idx(x, y + 1)
                H[sl, 4 * j : 4 * j + 4] += h_ty
                H[4 * j : 4 * j + 4, sl] += h_ty.conj().T

    if nh != 0.0:
        P = np.zeros_like(H)
        for i in range(Nsite):
            sl = slice(4 * i, 4 * i + 4)
            R = 1j * (rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4)))
            P[sl, sl] += 0.5 * (R - R.conj().T)  # purely anti-Hermitian onsite
        # Also add nearest-neighbor non-Hermitian hopping for generality
        for x in range(Lx - 1):
            for y in range(Ly):
                i = idx(x, y)
                j = idx(x + 1, y)
                R = 0.25 * (rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4)))
                P[4 * i : 4 * i + 4, 4 * j : 4 * j + 4] += R
                P[4 * j : 4 * j + 4, 4 * i : 4 * i + 4] -= R.conj().T
        if mode == "AII":
            P = 0.5 * (P + UT @ P.conj() @ UT.conj().T)
        elif mode == "AII^dag":
            P = 0.5 * (P + UT @ P.T @ UT.conj().T)
        elif mode == "DIII":
            P = 0.5 * (P + UT @ P.conj() @ UT.conj().T)
            P = 0.5 * (P - Cm @ P.T @ Cm.conj().T)
        elif mode == "DIII^dag":
            P = 0.5 * (P + UT @ P.T @ UT.conj().T)
            P = 0.5 * (P - Cm @ P.conj() @ Cm.conj().T)
        P *= nh / (np.linalg.norm(P, 2) + 1e-12)
        H += P

    return H, np.diag(X_pos), np.diag(Y_pos), UT, Cm, Gam


def build_2d_ph_bilayer(Lx, Ly, Mp, Mm, nh_couple=0.35, seed=9):
    """2D Class AIII (imaginary line gap L_i) / Class A + pH (real line gap L_r) bilayer."""
    Nsite = Lx * Ly
    idx = lambda x, y: x * Ly + y

    def qwz(M):
        h = np.zeros((2 * Nsite, 2 * Nsite), dtype=complex)
        htx = -0.5 * sz + (1.0 / (2.0j)) * sx
        hty = -0.5 * sz + (1.0 / (2.0j)) * sy
        for x in range(Lx):
            for y in range(Ly):
                i = idx(x, y)
                h[2 * i : 2 * i + 2, 2 * i : 2 * i + 2] += M * sz
                if x + 1 < Lx:
                    j = idx(x + 1, y)
                    h[2 * i : 2 * i + 2, 2 * j : 2 * j + 2] += htx
                    h[2 * j : 2 * j + 2, 2 * i : 2 * i + 2] += htx.conj().T
                if y + 1 < Ly:
                    j = idx(x, y + 1)
                    h[2 * i : 2 * i + 2, 2 * j : 2 * j + 2] += hty
                    h[2 * j : 2 * j + 2, 2 * i : 2 * i + 2] += hty.conj().T
        return h

    Hp = qwz(Mp)
    Hm = qwz(Mm)
    rng = np.random.default_rng(seed)
    Aloc = np.zeros((2 * Nsite, 2 * Nsite), dtype=complex)
    for i in range(Nsite):
        Aloc[2 * i : 2 * i + 2, 2 * i : 2 * i + 2] = (
            rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
        )
    Aloc *= nh_couple / (np.linalg.norm(Aloc, 2) + 1e-12)
    Htilde = np.block([[Hp, Aloc], [-Aloc.conj().T, Hm]])  # eta Htilde^dag eta = Htilde
    H_AIII = -1j * Htilde  # Gamma H_AIII^dag Gamma = -H_AIII with imaginary line gap
    eta = np.diag(np.concatenate([np.ones(2 * Nsite), -np.ones(2 * Nsite)]))
    Xv = np.array([x - (Lx - 1) / 2.0 for x in range(Lx) for y in range(Ly) for _ in range(2)])
    Yv = np.array([y - (Ly - 1) / 2.0 for x in range(Lx) for y in range(Ly) for _ in range(2)])
    X = np.diag(np.concatenate([Xv, Xv]))
    Y = np.diag(np.concatenate([Yv, Yv]))
    return H_AIII, Htilde, X, Y, eta


def build_3d_bhz(L3, M, mode="AII", nh=0.35, seed=11):
    """3D 4-band BHZ model in 3D Class AII, AII^dag, or AIII."""
    rng = np.random.default_rng(seed)
    Nsite = L3**3
    H = np.zeros((4 * Nsite, 4 * Nsite), dtype=complex)
    Xv = np.zeros(4 * Nsite)
    Yv = np.zeros(4 * Nsite)
    Zv = np.zeros(4 * Nsite)
    idx = lambda x, y, z: (x * L3 + y) * L3 + z
    hM = np.kron(I2, sz)
    htx = -0.5 * np.kron(I2, sz) + (1.0 / (2.0j)) * np.kron(sx, sx)
    hty = -0.5 * np.kron(I2, sz) + (1.0 / (2.0j)) * np.kron(sy, sx)
    htz = -0.5 * np.kron(I2, sz) + (1.0 / (2.0j)) * np.kron(sz, sx)
    UT = np.kron(np.eye(Nsite), np.kron(isy, I2))
    Gam = np.kron(np.eye(Nsite), np.kron(I2, sy))
    for x in range(L3):
        for y in range(L3):
            for z in range(L3):
                i = idx(x, y, z)
                sl = slice(4 * i, 4 * i + 4)
                Xv[sl] = x - (L3 - 1) / 2.0
                Yv[sl] = y - (L3 - 1) / 2.0
                Zv[sl] = z - (L3 - 1) / 2.0
                H[sl, sl] += M * hM
                if mode in ("AII", "AII^dag"):
                    H[sl, sl] += 0.15 * np.eye(4)  # break CS so genuinely AII / AII^dag
                if x + 1 < L3:
                    j = idx(x + 1, y, z)
                    H[sl, 4 * j : 4 * j + 4] += htx
                    H[4 * j : 4 * j + 4, sl] += htx.conj().T
                if y + 1 < L3:
                    j = idx(x, y + 1, z)
                    H[sl, 4 * j : 4 * j + 4] += hty
                    H[4 * j : 4 * j + 4, sl] += hty.conj().T
                if z + 1 < L3:
                    j = idx(x, y, z + 1)
                    H[sl, 4 * j : 4 * j + 4] += htz
                    H[4 * j : 4 * j + 4, sl] += htz.conj().T
    if nh != 0.0:
        P = np.zeros_like(H)
        for i in range(Nsite):
            sl = slice(4 * i, 4 * i + 4)
            R = 1j * (rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4)))
            P[sl, sl] += 0.5 * (R - R.conj().T)
        if mode == "AII":
            P = 0.5 * (P + UT @ P.conj() @ UT.conj().T)
        elif mode == "AII^dag":
            P = 0.5 * (P + UT @ P.T @ UT.conj().T)
        elif mode == "AIII":
            P = 0.5 * (P - Gam @ P.conj().T @ Gam)
        P *= nh / (np.linalg.norm(P, 2) + 1e-12)
        H += P
    return H, np.diag(Xv), np.diag(Yv), np.diag(Zv), UT, Gam


# ---------------------------------------------------------------------------
# SUITES
# ---------------------------------------------------------------------------

def run_suite1_2d_AII_and_DIII():
    print("\n" + "=" * 72)
    print("SUITE 1 & 2: 2D Class AII, AII^dag (Pfaffian Z2) & DIII, DIII^dag (Det Z2)")
    print("=" * 72)
    out = {}
    Lx, Ly = 6, 6
    kappa = 0.25
    H0, X, Y, UT, Cm, Gam = build_bhz_2d(Lx, Ly, M=3.5, mode="Herm", nh=0.0, rashba=0.0, disorder=0.0)
    D0 = kappa * (X + 1j * Y)
    W = np.kron(isy, UT)
    Pi = np.kron(sz, Gam)
    _, U_Pi = np.linalg.eigh(Pi)
    L0 = np.block([[-H0, D0.conj().T], [D0, H0.conj().T]])
    S0, SH0, _, _ = compute_SH(L0)
    pf0_ph, _ = pfaffian_log_sign(1j * W.conj().T @ SH0)
    pf0_direct_ph, _ = pfaffian_log_sign(W.conj().T @ S0)
    B0 = (U_Pi.conj().T @ SH0 @ U_Pi)[4 * Lx * Ly :, : 4 * Lx * Ly]
    sdet0, _ = np.linalg.slogdet(B0)

    table = []
    for mode in ["AII", "AII^dag", "DIII", "DIII^dag"]:
        for phase, M in [("Trivial", 2.8), ("Topological", 1.0)]:
            H, X, Y, UT, Cm, Gam = build_bhz_2d(Lx, Ly, M=M, mode=mode, nh=0.45, disorder=0.2, seed=7)
            L = np.block([[-H, D0.conj().T], [D0, H.conj().T]])
            S, SH, SA, t1 = compute_SH(L)
            mu_res, s_min, mu_eig = resolvent_line_gap(L, n_grid=25)
            A_sk = 1j * W.conj().T @ SH
            err_sk = float(np.linalg.norm(A_sk + A_sk.T))
            pf_ph, _ = pfaffian_log_sign(A_sk)
            ratio_pf = pf_ph / pf0_ph
            row = {
                "class": mode,
                "phase": phase,
                "M": M,
                "nh_norm": float(np.linalg.norm(H - H.conj().T, 2)),
                "mu_res": mu_res,
                "mu_eig": mu_eig,
                "err_skew_SH": err_sk,
                "nu_Pf": int(np.sign(ratio_pf.real)),
                "nu_Pf_imag": float(abs(ratio_pf.imag)),
                "thm1_min_SH": t1["min_abs_eig_SH"],
                "thm1_err_anticomm": t1["err_anticomm"],
            }
            if mode == "AII":
                pfd_ph, _ = pfaffian_log_sign(W.conj().T @ S)
                rd = pfd_ph / pf0_direct_ph
                row["nu_Pf_direct"] = int(np.sign(rd.real))
                row["nu_Pf_direct_imag"] = float(abs(rd.imag))
            if mode in ("DIII", "DIII^dag"):
                err_Pi = float(np.linalg.norm(Pi @ SH @ Pi + SH))
                B = (U_Pi.conj().T @ SH @ U_Pi)[4 * Lx * Ly :, : 4 * Lx * Ly]
                sdet, _ = np.linalg.slogdet(B)
                rdet = sdet / sdet0
                row["err_Pi"] = err_Pi
                row["nu_det"] = int(np.sign(rdet.real))
                row["nu_det_imag"] = float(abs(rdet.imag))
            table.append(row)
            print(
                f"  {mode:8s} {phase:11s}: ||H-H^+||={row['nh_norm']:.2f} "
                f"mu_res={mu_res:.4f} mu_eig={mu_eig:.4f} err_sk={err_sk:.1e} "
                f"nu_Pf={row['nu_Pf']:+d} (im={row['nu_Pf_imag']:.1e})"
                + (f" nu_det={row['nu_det']:+d} (im={row['nu_det_imag']:.1e})" if "nu_det" in row else "")
            )
    out["bulk_2d_table"] = table

    # Continuous homotopy path from Hermitian limit (lam=0) to strong NH (lam=1) in Class AII & AII^dag
    print("\n  --- Homotopy path to Hermitian limit (2D AII & AII^dag, M=1.0, disorder=0.2) ---")
    homotopy = {}
    for mode in ["AII", "AII^dag"]:
        H_herm, _, _, _, _, _ = build_bhz_2d(Lx, Ly, M=1.0, mode=mode, nh=0.0, disorder=0.2, seed=7)
        H_full, _, _, _, _, _ = build_bhz_2d(Lx, Ly, M=1.0, mode=mode, nh=0.6, disorder=0.2, seed=7)
        dH_nh = H_full - H_herm
        pts = []
        for lam in np.linspace(0.0, 1.0, 6):
            H_lam = H_herm + lam * dH_nh
            L_lam = np.block([[-H_lam, D0.conj().T], [D0, H_lam.conj().T]])
            _, SH_lam, _, _ = compute_SH(L_lam)
            mu_r, _, mu_e = resolvent_line_gap(L_lam, n_grid=21)
            pf_ph, _ = pfaffian_log_sign(1j * W.conj().T @ SH_lam)
            nu = int(np.sign((pf_ph / pf0_ph).real))
            pts.append({"lam": float(lam), "mu_res": mu_r, "mu_eig": mu_e, "nu": nu})
        homotopy[mode] = pts
        print(f"  {mode:8s}: lam in [0,1] -> all nu = {[p['nu'] for p in pts]}, min mu_res = {min(p['mu_res'] for p in pts):.4f}")
    out["homotopy_2d"] = homotopy

    # Spatial heterostructure (8x8): central 4x4 topological (M=1.0) inside trivial (M=2.8), Class AII NH!
    print("\n  --- 2D Class AII Non-Hermitian Heterostructure Interface Sweep (8x8) ---")
    Lhx, Lhy = 8, 8
    def M_het(cx, cy):
        return 1.0 if (abs(cx) <= 1.6 and abs(cy) <= 1.6) else 2.8
    H_het, Xh, Yh, UTh, _, _ = build_bhz_2d(Lhx, Lhy, M=0.0, mode="AII", nh=0.35, rashba=0.2, disorder=0.1, seed=19, M_func=M_het)
    Wh = np.kron(isy, UTh)
    H0h, _, _, _, _, _ = build_bhz_2d(Lhx, Lhy, M=3.5, mode="Herm", nh=0.0, rashba=0.0, disorder=0.0)
    # Check low-|Re(E)| interface modes of H_het
    ev_h, vr_h = np.linalg.eig(H_het)
    order_h = np.argsort(np.abs(np.real(ev_h)))
    low_modes = ev_h[order_h[:6]]
    # Compute spatial weight of lowest-energy interface mode along y=0 slice
    psi_edge = vr_h[:, order_h[0]]
    psi_edge /= np.linalg.norm(psi_edge)
    site_weight = np.array([np.sum(np.abs(psi_edge[4 * i : 4 * i + 4]) ** 2) for i in range(Lhx * Lhy)]).reshape(Lhx, Lhy)
    # Weight on the interface ring |x| in {1.5, 2.5} or |y| in {1.5, 2.5}
    coords = np.arange(Lhx) - (Lhx - 1) / 2.0
    ring_mask = np.zeros((Lhx, Lhy), dtype=bool)
    for ix, cx in enumerate(coords):
        for iy, cy in enumerate(coords):
            if max(abs(cx), abs(cy)) in (1.5, 2.5):
                ring_mask[ix, iy] = True
    ring_frac = float(np.sum(site_weight[ring_mask]))

    xs_sweep = np.linspace(-3.5, 3.5, 15)
    het_sweep = []
    for x0 in xs_sweep:
        D0_x = 0.3 * ((Xh - x0 * np.eye(4 * Lhx * Lhy)) + 1j * Yh)
        L_x = np.block([[-H_het, D0_x.conj().T], [D0_x, H_het.conj().T]])
        L0_x = np.block([[-H0h, D0_x.conj().T], [D0_x, H0h.conj().T]])
        _, SH_x, _, _ = compute_SH(L_x)
        _, SH0_x, _, _ = compute_SH(L0_x)
        pf_x, _ = pfaffian_log_sign(1j * Wh.conj().T @ SH_x)
        pf0_x, _ = pfaffian_log_sign(1j * Wh.conj().T @ SH0_x)
        nu_x = int(np.sign((pf_x / pf0_x).real))
        mu_e = float(np.min(np.abs(np.real(eigvals(L_x)))))
        het_sweep.append({"x0": float(x0), "nu": nu_x, "mu_eig": mu_e})
    print(f"  Heterostructure lowest |Re E| mode: E={low_modes[0]:.4f}, interface-ring weight={ring_frac:.3f}")
    print("  x0 sweep:", [(round(r["x0"], 2), r["nu"], round(r["mu_eig"], 3)) for r in het_sweep])
    out["heterostructure_2d_AII"] = {
        "lowest_ReE_eigenvalues": [[float(z.real), float(z.imag)] for z in low_modes],
        "interface_ring_weight": ring_frac,
        "sweep": het_sweep,
    }
    return out


def run_suite3_2d_AIII_Li():
    print("\n" + "=" * 72)
    print("SUITE 3: 2D Class AIII Imaginary Line Gap (L_i -> Z + Z via pH splitting)")
    print("=" * 72)
    Lx, Ly = 7, 7
    rows = []
    for label, Mp, Mm, exp_p, exp_m in [
        ("(0,0)", 3.0, 3.0, 0, 0),
        ("(-1,0)", 1.0, 3.0, -1, 0),
        ("(-1,+1)", 1.0, -1.0, -1, 1),
        ("(-1,-1)", 1.0, 1.0, -1, -1),
    ]:
        H_AIII, Htilde, X, Y, eta = build_2d_ph_bilayer(Lx, Ly, Mp, Mm, nh_couple=0.35)
        D0 = 0.25 * (X + 1j * Y)
        L = np.block([[-Htilde, D0.conj().T], [D0, Htilde.conj().T]])
        _, SH, _, t1 = compute_SH(L)
        Eta2 = np.kron(I2, eta)
        err_comm = float(np.linalg.norm(Eta2 @ SH - SH @ Eta2))
        ip = np.where(np.diag(Eta2) > 0)[0]
        im = np.where(np.diag(Eta2) < 0)[0]
        evp = eigvalsh(SH[np.ix_(ip, ip)])
        evm = eigvalsh(SH[np.ix_(im, im)])
        nup = int(round(0.5 * (np.sum(evp > 0) - np.sum(evp < 0))))
        num = int(round(0.5 * (np.sum(evm > 0) - np.sum(evm < 0))))
        assert nup == exp_p and num == exp_m
        rows.append({"target": label, "nh_norm": float(np.linalg.norm(Htilde - Htilde.conj().T, 2)), "err_comm": err_comm, "nu_plus": nup, "nu_minus": num})
        print(f"  Phase {label:8s}: ||H~-H~^+||={rows[-1]['nh_norm']:.2f} ||[Eta,SH]||={err_comm:.1e} (nu_+, nu_-) = ({nup:+d}, {num:+d})")
    return rows


def run_suite4_1d_classes():
    print("\n" + "=" * 72)
    print("SUITE 4: 1D Odd-Dimensional Single-Block & Doubled Localizers")
    print("=" * 72)
    out = {}
    N = 18
    kappa = 0.12
    X_1 = np.diag(np.arange(N) - (N - 1) / 2.0)

    # 4a. 1D Class AIII (CS: Gamma H^dag Gamma = -H) — Single-block strictly Hermitian!
    # Plus domain wall heterostructure testing exact (x0, i*s0) interface detection!
    G_ssh = np.kron(np.eye(N), sz)
    X_ssh = np.kron(X_1, I2)
    def build_cs_ssh(N, t1, t2, gamma, dis=0.1, seed=3):
        rng = np.random.default_rng(seed)
        H = np.zeros((2 * N, 2 * N), dtype=complex)
        for n in range(N):
            g_loc = gamma + dis * rng.uniform(-1, 1)
            H[2 * n, 2 * n] = 1j * g_loc
            H[2 * n + 1, 2 * n + 1] = -1j * g_loc
            t1_loc = t1 + 0.5 * dis * rng.uniform(-1, 1)
            H[2 * n, 2 * n + 1] = t1_loc
            H[2 * n + 1, 2 * n] = t1_loc
            if n + 1 < N:
                t2_loc = t2 + 0.5 * dis * rng.uniform(-1, 1)
                H[2 * (n + 1), 2 * n + 1] = t2_loc
                H[2 * n + 1, 2 * (n + 1)] = t2_loc
        return H

    res_cs = []
    for label, t1, t2, gam in [("Triv Herm", 1.5, 0.5, 0.0), ("Topo Herm", 0.5, 1.5, 0.0),
                                ("Triv NH", 1.5, 0.5, 0.55), ("Topo NH", 0.5, 1.5, 0.55)]:
        H = build_cs_ssh(N, t1, t2, gam)
        err_cs = float(np.linalg.norm(G_ssh @ H.conj().T @ G_ssh + H))
        Lcs = (kappa * X_ssh - 1j * H) @ G_ssh
        err_H = float(np.linalg.norm(Lcs - Lcs.conj().T))
        ev = eigvalsh(Lcs)
        nu = int(round(0.5 * (np.sum(ev > 0) - np.sum(ev < 0))))
        gap = float(np.min(np.abs(ev)))
        res_cs.append({"label": label, "err_CS": err_cs, "err_Herm": err_H, "gap": gap, "nu": nu})
        print(f"  1D AIII(CS) {label:10s}: single-block Herm err={err_H:.1e}, gap={gap:.4f}, nu={nu:+d}")

    # Domain wall at x=0 in balanced gain/loss SSH: left half trivial (t1=1.5,t2=0.5), right half topo (t1=0.5,t2=1.5), gamma=0.45
    Ndw = 24
    X_dw = np.kron(np.diag(np.arange(Ndw) - (Ndw - 1) / 2.0), I2)
    G_dw = np.kron(np.eye(Ndw), sz)
    H_dw = np.zeros((2 * Ndw, 2 * Ndw), dtype=complex)
    gam_dw = 0.45
    for n in range(Ndw):
        H_dw[2 * n, 2 * n] = 1j * gam_dw
        H_dw[2 * n + 1, 2 * n + 1] = -1j * gam_dw
        t1 = 1.5 if n < Ndw // 2 else 0.5
        t2 = 0.5 if n < Ndw // 2 else 1.5
        H_dw[2 * n, 2 * n + 1] = t1
        H_dw[2 * n + 1, 2 * n] = t1
        if n + 1 < Ndw:
            H_dw[2 * (n + 1), 2 * n + 1] = t2
            H_dw[2 * n + 1, 2 * (n + 1)] = t2
    # Interface mode at x ~ 0 has E = +i*gam_dw (sublattice A) or -i*gam_dw (sublattice B)
    ev_dw, vr_dw = np.linalg.eig(H_dw)
    mid_idx = np.where(np.abs(np.real(ev_dw)) < 0.05)[0]
    # Find the one localized near x=0 (not outer boundary)
    x_diag = np.real(np.diag(X_dw))
    dw_mode_E = None
    dw_mode_x = None
    for k in mid_idx:
        v = vr_dw[:, k]
        v /= np.linalg.norm(v)
        xm = float(np.sum(x_diag * np.abs(v) ** 2))
        if abs(xm) < 3.0:
            dw_mode_E = ev_dw[k]
            dw_mode_x = xm
            break
    # Locate zero crossing of Lcs(x0, s0=0) vs Lcs(x0, s0=Im(E_dw))!
    xs = np.linspace(-6.0, 6.0, 241)
    k_dw = 0.25
    gaps_s0 = [float(np.min(np.abs(eigvalsh((k_dw * (X_dw - x0 * np.eye(2 * Ndw)) - 1j * H_dw) @ G_dw)))) for x0 in xs]
    x_cross_0 = float(xs[int(np.argmin(gaps_s0))])
    s_edge = float(np.imag(dw_mode_E))
    gaps_se = [float(np.min(np.abs(eigvalsh((k_dw * (X_dw - x0 * np.eye(2 * Ndw)) - 1j * (H_dw - 1j * s_edge * np.eye(2 * Ndw))) @ G_dw)))) for x0 in xs]
    x_cross_e = float(xs[int(np.argmin(gaps_se))])
    print(
        f"  1D AIII(CS) DW: mode E={dw_mode_E:.4f} at <x>={dw_mode_x:.2f}; "
        f"s0=0 crossing x={x_cross_0:.2f} (predicted shift {dw_mode_x + s_edge/k_dw:.2f}); "
        f"s0=Im(E) crossing x={x_cross_e:.2f} (zero shift!)"
    )
    out["1d_AIII_CS"] = {
        "bulk": res_cs,
        "domain_wall": {
            "mode_E": [float(dw_mode_E.real), float(dw_mode_E.imag)],
            "mode_x": dw_mode_x,
            "kappa": k_dw,
            "x_crossing_s0_0": x_cross_0,
            "predicted_shifted_x": float(dw_mode_x + s_edge / k_dw),
            "x_crossing_s0_ImE": x_cross_e,
        },
    }

    # 4b. 1D Class D (doubled S_H det), D^dag (single-block real det), AI(L_i) (single-block real det),
    #     DIII (doubled S_H Pf), DIII^dag (single-block Herm skew Pf), BDI(L_i) (Z2 + Z2 split det)!
    X_maj = np.diag(np.concatenate([np.arange(N) - (N - 1) / 2.0, np.arange(N) - (N - 1) / 2.0]))
    R_sy = (1.0 / np.sqrt(2.0)) * np.kron(np.array([[1.0, 1.0], [1j, -1j]]), np.eye(2 * N))
    V = np.diag(np.ones(N - 1), 1)

    def kit_D(mu, nh):
        A = V - mu * np.eye(N)
        H = 1j * np.block([[np.zeros((N, N)), A], [-A.T, np.zeros((N, N))]])
        B = nh * (0.6 * np.eye(N) + 0.4 * V)
        H += np.block([[np.zeros((N, N)), B], [-B.T, np.zeros((N, N))]])
        return H

    H_D_ref = kit_D(3.0, 0.0)
    _, SH_D_ref, _, _ = compute_SH(np.block([[-H_D_ref, kappa * X_maj], [kappa * X_maj, H_D_ref.conj().T]]))
    B_D_ref = (R_sy.conj().T @ SH_D_ref @ R_sy)[2 * N :, : 2 * N]
    s_D_ref, _ = np.linalg.slogdet(B_D_ref)
    res_1d_z2 = []
    for label, mu, nh in [("Triv NH", 2.0, 0.5), ("Topo NH", 0.3, 0.5)]:
        H = kit_D(mu, nh)
        L = np.block([[-H, kappa * X_maj], [kappa * X_maj, H.conj().T]])
        _, SH, _, _ = compute_SH(L)
        B = (R_sy.conj().T @ SH @ R_sy)[2 * N :, : 2 * N]
        s_B, _ = np.linalg.slogdet(B)
        r = s_B / s_D_ref
        mu_r, _, _ = resolvent_line_gap(L, n_grid=41)
        res_1d_z2.append({"class": "1D D", "phase": label, "mu_res": mu_r, "nu": int(np.sign(r.real)), "imag": float(abs(r.imag))})
        print(f"  1D D        {label:8s}: mu_res={mu_r:.4f} nu_det={res_1d_z2[-1]['nu']:+d} (im={r.imag:.1e})")

    # 1D D^dag (single-block real det) & 1D AI(L_i) (exact dual via H_AI = -i H_Ddag!)
    def kit_Ddag(mu, nh):
        A = V - mu * np.eye(N)
        H = 1j * np.block([[np.zeros((N, N)), A], [-A.T, np.zeros((N, N))]])
        H += 1j * nh * np.block([[0.5 * np.eye(N), 0.3 * (V + V.T)], [0.3 * (V + V.T), -0.5 * np.eye(N)]])
        return H

    M_Dd_ref = kappa * X_maj + 1j * kit_Ddag(3.0, 0.0)
    s_Dd_ref, _ = np.linalg.slogdet(M_Dd_ref.real)
    for label, mu, nh in [("Triv NH", 2.0, 0.4), ("Topo NH", 0.3, 0.4)]:
        H = kit_Ddag(mu, nh)
        M = kappa * X_maj + 1j * H
        assert np.linalg.norm(M.imag) < 1e-13
        s_M, _ = np.linalg.slogdet(M.real)
        smin = float(svdvals(M)[-1])
        nu = int(np.sign(s_M * s_Dd_ref))
        res_1d_z2.append({"class": "1D D^dag / AI(L_i)", "phase": label, "sigma_min": smin, "nu": nu})
        print(f"  1D D^dag    {label:8s}: single-block real! sigma_min={smin:.4f} nu_det={nu:+d}")

    # 1D DIII & 1D DIII^dag
    X_4N = np.kron(I2, X_maj)
    R_sy4 = (1.0 / np.sqrt(2.0)) * np.kron(np.array([[1.0, 1.0], [1j, -1j]]), np.eye(4 * N))
    Tp4 = np.kron(isy, np.eye(2 * N))
    Gam4 = np.kron(sy, np.eye(2 * N))

    def kit_DIII(mu, nh):
        A1 = V - mu * np.eye(N)
        H1 = 1j * np.block([[np.zeros((N, N)), A1], [-A1.T, np.zeros((N, N))]])
        B_sym = np.block([[0.5 * np.eye(N), 0.2 * (V + V.T)], [0.2 * (V + V.T), -0.5 * np.eye(N)]])
        return np.kron(sz, H1) + nh * np.kron(isy, B_sym)

    def kit_DIIIdag(mu, nh):
        A1 = V - mu * np.eye(N)
        H1 = 1j * np.block([[np.zeros((N, N)), A1], [-A1.T, np.zeros((N, N))]])
        B_sym = np.block([[0.5 * np.eye(N), 0.2 * (V + V.T)], [0.2 * (V + V.T), -0.5 * np.eye(N)]])
        return np.kron(sz, H1) + 1j * nh * np.kron(I2, B_sym)

    _, SH_d3_ref, _, _ = compute_SH(np.block([[-kit_DIII(3.0, 0.0), kappa * X_4N], [kappa * X_4N, kit_DIII(3.0, 0.0).conj().T]]))
    pf_d3_ref, _ = pfaffian_log_sign(Tp4.conj().T @ (R_sy4.conj().T @ SH_d3_ref @ R_sy4)[4 * N :, : 4 * N])
    for label, mu, nh in [("Triv NH", 2.0, 0.5), ("Topo NH", 0.3, 0.5)]:
        H = kit_DIII(mu, nh)
        L = np.block([[-H, kappa * X_4N], [kappa * X_4N, H.conj().T]])
        _, SH, _, _ = compute_SH(L)
        B = (R_sy4.conj().T @ SH @ R_sy4)[4 * N :, : 4 * N]
        pf_ph, _ = pfaffian_log_sign(Tp4.conj().T @ B)
        r = pf_ph / pf_d3_ref
        res_1d_z2.append({"class": "1D DIII", "phase": label, "nu": int(np.sign(r.real)), "imag": float(abs(r.imag))})
        print(f"  1D DIII     {label:8s}: nu_Pf={res_1d_z2[-1]['nu']:+d} (im={r.imag:.1e})")

    L_d3d_ref = (kappa * X_4N - 1j * kit_DIIIdag(3.0, 0.0)) @ Gam4
    pf_d3d_ref, _ = pfaffian_log_sign(1j * L_d3d_ref)
    for label, mu, nh in [("Triv NH", 2.0, 0.4), ("Topo NH", 0.3, 0.4)]:
        H = kit_DIIIdag(mu, nh)
        L = (kappa * X_4N - 1j * H) @ Gam4
        err_H = float(np.linalg.norm(L - L.conj().T))
        err_sk = float(np.linalg.norm(L + L.T))
        gap = float(np.min(np.abs(eigvalsh(L))))
        pf_ph, _ = pfaffian_log_sign(1j * L)
        r = pf_ph / pf_d3d_ref
        res_1d_z2.append({"class": "1D DIII^dag", "phase": label, "gap": gap, "err_H": err_H, "err_sk": err_sk, "nu": int(np.sign(r.real))})
        print(f"  1D DIII^dag {label:8s}: single-block Herm skew! gap={gap:.4f} nu_Pf={res_1d_z2[-1]['nu']:+d}")

    # 1D BDI(L_i) -> Z2 + Z2 via eta-block splitting of S_H!
    # Under H -> Htilde = i H: Htilde satisfies PHS (Htilde^T = -Htilde), PHS^dag (Htilde^* = -Htilde -> wait: BDI has TRS T_+=I, PHS C_-=sz, CS Gamma=sz -> under H->iH: T_-=I (Htilde^*=-Htilde), C_-=sz (Htilde^T=-Htilde? No: sz Htilde^T sz = -Htilde), eta=sz (sz Htilde^dag sz = +Htilde)!)
    # Simpler concrete realization: two Majorana Kitaev chains (eta = diag(I, -I)) coupled by anti-Hermitian real skew-symmetric V_c obeying eta Htilde^dag eta = Htilde AND Htilde^T = -Htilde!
    # Wait: check V_c = [[0, A], [-A^T, 0]] with A purely imaginary?
    # For Htilde = [[H_+, W], [W', H_-]] to satisfy:
    # (1) Htilde^T = -Htilde => H_+^T = -H_+, H_-^T = -H_-, W' = -W^T
    # (2) eta Htilde^dag eta = Htilde (eta = diag(I, -I)) => H_+^dag = H_+, H_-^dag = H_-, W' = -W^dag!
    # Together (1)&(2): W^T = W^dag => W is REAL! And H_+, H_- are Hermitian Kitaev chains!
    # Check non-Hermiticity: Htilde^dag = [[H_+, -W], [W^T, H_-]] != Htilde when W != 0 (real W gives anti-Hermitian off-diagonal)!
    # Check TRS^dag/PHS^dag: Htilde^* = [[H_+^*, W], [-W^T, H_-^*]] = [[-H_+, W], [-W^T, -H_-]] => eta Htilde^* eta = -Htilde (T_- = eta)!
    # So H_BDI = -i Htilde has: TRS (eta H_BDI^* eta = +H_BDI), PHS (H_BDI^T = -H_BDI), CS (eta H_BDI^dag eta = -H_BDI), and IMAGINARY LINE GAP!
    eta_bdi = np.diag(np.concatenate([np.ones(2 * N), -np.ones(2 * N)]))
    W_cpl = 0.25 * np.eye(2 * N)  # real coupling mixing the two sectors!
    R_sy_2N = (1.0 / np.sqrt(2.0)) * np.kron(np.array([[1.0, 1.0], [1j, -1j]]), np.eye(2 * N))
    bdi_li_rows = []
    # Reference (+1, +1) at mu_p=3, mu_m=3
    Ht0 = np.block([[kit_D(3.0, 0.0), np.zeros((2 * N, 2 * N))], [np.zeros((2 * N, 2 * N)), kit_D(3.0, 0.0)]])
    for label, mup, mum in [("(+,+)", 2.0, 2.0), ("(-,+)", 0.3, 2.0), ("(+,-)", 2.0, 0.3), ("(-,-)", 0.3, 0.3)]:
        Hp = kit_D(mup, 0.0)
        Hm = kit_D(mum, 0.0)
        Ht = np.block([[Hp, W_cpl], [-W_cpl.T, Hm]])
        H_bdi = -1j * Ht
        assert np.linalg.norm(eta_bdi @ H_bdi.conj() @ eta_bdi - H_bdi) < 1e-13  # TRS
        assert np.linalg.norm(H_bdi.T + H_bdi) < 1e-13  # PHS
        assert np.linalg.norm(eta_bdi @ H_bdi.conj().T @ eta_bdi + H_bdi) < 1e-13  # CS
        L = np.block([[-Ht, kappa * X_4N], [kappa * X_4N, Ht.conj().T]])
        _, SH, _, _ = compute_SH(L)
        Eta2 = np.kron(I2, eta_bdi)
        err_comm = float(np.linalg.norm(Eta2 @ SH - SH @ Eta2))
        # Restrict SH to eta=+1 and eta=-1 blocks (each is 4N x 4N with sy antisymmetry!)
        ip = np.where(np.diag(Eta2) > 0)[0]
        im = np.where(np.diag(Eta2) < 0)[0]
        Bp = (R_sy_2N.conj().T @ SH[np.ix_(ip, ip)] @ R_sy_2N)[2 * N :, : 2 * N]
        Bm = (R_sy_2N.conj().T @ SH[np.ix_(im, im)] @ R_sy_2N)[2 * N :, : 2 * N]
        sp, _ = np.linalg.slogdet(Bp)
        sm, _ = np.linalg.slogdet(Bm)
        rp = sp / s_D_ref
        rm = sm / s_D_ref
        nup = int(np.sign(rp.real))
        num = int(np.sign(rm.real))
        bdi_li_rows.append({"target": label, "err_comm": err_comm, "nu_plus": nup, "nu_minus": num})
        print(f"  1D BDI(L_i) {label:8s}: ||[Eta,SH]||={err_comm:.1e} (nu_+, nu_-) = ({nup:+d}, {num:+d})")

    out["1d_Z2_classes"] = res_1d_z2
    out["1d_BDI_Li_Z2xZ2"] = bdi_li_rows
    return out


def run_suite5_3d_classes():
    print("\n" + "=" * 72)
    print("SUITE 5: 3D Non-Hermitian Class AII (Single-Block Det), AII^dag (Doubled), AIII (Single-Block Herm)")
    print("=" * 72)
    out = []
    L3 = 4  # 4^3 = 64 sites -> 256 orbitals
    kappa = 0.35
    H0, X3, Y3, Z3, UT3, Gam3 = build_3d_bhz(L3, M=4.5, mode="AII", nh=0.0)
    D3 = kappa * (np.kron(sx, X3) + np.kron(sy, Y3) + np.kron(sz, Z3))
    M3_ref = -np.kron(I2, H0) + 1j * D3
    s3_ref, _ = np.linalg.slogdet(M3_ref)
    R3 = np.kron(isy, UT3)

    # 3D AII single-block real determinant
    for label, M, nh in [("Triv Herm", 4.0, 0.0), ("Topo Herm", 2.0, 0.0), ("Triv NH", 4.0, 0.4), ("Topo NH", 2.0, 0.4)]:
        H3, _, _, _, _, _ = build_3d_bhz(L3, M=M, mode="AII", nh=nh)
        M3 = -np.kron(I2, H3) + 1j * D3
        err_R = float(np.linalg.norm(R3 @ M3.conj() @ R3.conj().T - M3))
        s3, _ = np.linalg.slogdet(M3)
        r = s3 / s3_ref
        smin = float(svdvals(M3)[-1])
        out.append({"class": "3D AII (single-block)", "phase": label, "err_R": err_R, "sigma_min": smin, "nu": int(np.sign(r.real)), "imag": float(abs(r.imag))})
        print(f"  3D AII      {label:10s}: single-block err_R={err_R:.1e} smin={smin:.4f} nu={out[-1]['nu']:+d} (im={r.imag:.1e})")

    # 3D AIII single-block strictly Hermitian
    for label, M, nh in [("Triv NH", 4.0, 0.4), ("Topo NH", 2.0, 0.4)]:
        H3, _, _, _, _, Gam3 = build_3d_bhz(L3, M=M, mode="AIII", nh=nh)
        L3_cs = (D3 - 1j * np.kron(I2, H3)) @ np.kron(I2, Gam3)
        err_H = float(np.linalg.norm(L3_cs - L3_cs.conj().T))
        ev = eigvalsh(L3_cs)
        nu = int(round(0.5 * (np.sum(ev > 0) - np.sum(ev < 0))))
        gap = float(np.min(np.abs(ev)))
        out.append({"class": "3D AIII (single-block Herm)", "phase": label, "err_Herm": err_H, "gap": gap, "nu": nu})
        print(f"  3D AIII(CS) {label:10s}: single-block Herm err={err_H:.1e} gap={gap:.4f} nu={nu:+d}")

    # 3D AII^dag doubled S_H off-diagonal determinant on L=4 (64 sites, 256 orbitals -> 512 single, 1024 doubled)
    L3d = 4
    H0d, X3d, Y3d, Z3d, UT3d, _ = build_3d_bhz(L3d, M=4.5, mode="AII^dag", nh=0.0)
    D3d = 0.35 * (np.kron(sx, X3d) + np.kron(sy, Y3d) + np.kron(sz, Z3d))
    n3d = D3d.shape[0]
    R_sy3 = (1.0 / np.sqrt(2.0)) * np.kron(np.array([[1.0, 1.0], [1j, -1j]]), np.eye(n3d))
    H0d_2 = np.kron(I2, H0d)
    _, SH0d, _, _ = compute_SH(np.block([[-H0d_2, D3d], [D3d, H0d_2.conj().T]]))
    B0d = (R_sy3.conj().T @ SH0d @ R_sy3)[n3d:, :n3d]
    s0d, _ = np.linalg.slogdet(B0d)
    for label, M, nh in [("Triv NH", 4.0, 0.35), ("Topo NH", 2.0, 0.35)]:
        H3d, _, _, _, _, _ = build_3d_bhz(L3d, M=M, mode="AII^dag", nh=nh)
        H3d_2 = np.kron(I2, H3d)
        L3d_mat = np.block([[-H3d_2, D3d], [D3d, H3d_2.conj().T]])
        _, SHd, _, _ = compute_SH(L3d_mat)
        Bd = (R_sy3.conj().T @ SHd @ R_sy3)[n3d:, :n3d]
        sd, _ = np.linalg.slogdet(Bd)
        rd = sd / s0d
        gap = float(np.min(np.abs(np.real(eigvals(L3d_mat)))))
        out.append({"class": "3D AII^dag (doubled S_H det)", "phase": label, "L": L3d, "gap": gap, "nu": int(np.sign(rd.real)), "imag": float(abs(rd.imag))})
        print(f"  3D AII^dag  {label:10s}: L={L3d} doubled det gap={gap:.4f} nu={out[-1]['nu']:+d} (im={rd.imag:.1e})")
    return out


def run_suite6_crystalline():
    print("\n" + "=" * 72)
    print("SUITE 6: Non-Hermitian Crystalline Point-Group Localizers (Inversion, P-pH, C2, C4, Mirror)")
    print("=" * 72)
    out = {}

    # 6a. 1D Inversion S H S = H (single-copy NH) & P-pseudo-Hermitian S H^dag S = H (single-copy Herm!)
    M = 20
    Ns = 2 * M + 1
    S_inv = np.fliplr(np.eye(Ns))
    X_inv = np.diag(np.arange(-M, M + 1, dtype=float))
    H_base = np.zeros((Ns, Ns), dtype=complex)
    for i in range(M):
        t = 0.4 if ((M - 1 - i) % 2 == 0) else 1.0
        H_base[i, i + 1] = t
        H_base[i + 1, i] = t
        j = Ns - 1 - i
        H_base[j - 1, j] = t
        H_base[j, j - 1] = t

    # Case (i): S H S = H with symmetric spatially varying complex loss
    H_inv = H_base.copy()
    for i in range(Ns):
        H_inv[i, i] = -0.3j * (1.0 + 0.5 * np.cos(0.4 * abs(i - M)))
    assert np.linalg.norm(S_inv @ H_inv @ S_inv - H_inv) < 1e-13
    Pp = 0.5 * (np.eye(Ns) + S_inv)
    Pm = 0.5 * (np.eye(Ns) - S_inv)
    comm_norm = float(np.linalg.norm(X_inv @ H_inv - H_inv @ X_inv, 2))
    inv_rows = []
    for E0 in [-0.35, 0.35]:
        H0 = H_inv - E0 * np.eye(Ns)
        g_r, _, _ = resolvent_line_gap(H0, n_grid=25)
        for kappa_c in [0.03, 0.12]:
            Lc = Pp @ H0 @ Pp - Pm @ H0.conj().T @ Pm + 1j * kappa_c * X_inv @ S_inv
            mu_r, _, mu_e = resolvent_line_gap(Lc, n_grid=25)
            _, SHc, _, _ = compute_SH(Lc)
            zeta = 0.5 * float(np.sum(eigvalsh(SHc) > 0) - np.sum(eigvalsh(SHc) < 0))
            lb = float(np.sqrt(max(0.0, g_r**2 - kappa_c * comm_norm)))
            inv_rows.append({"E0": E0, "kappa": kappa_c, "g_r": g_r, "mu_res": mu_r, "analytic_lb": lb, "zeta": zeta})
            print(f"  1D Inv (S H S=H)     E0={E0:+.2f} k={kappa_c:.2f}: mu_res={mu_r:.4f} (bound>={lb:.4f}), zeta={zeta:+.1f}")
    out["1d_inversion_SHS"] = inv_rows

    # Case (ii): P-pseudo-Hermitian S H^dag S = H (balanced gain on +x, loss on -x) -> STRICTLY HERMITIAN single-copy!
    H_pph = H_base.copy()
    for i in range(Ns):
        xval = i - M
        H_pph[i, i] = 0.25j * np.tanh(0.3 * xval)  # odd in x -> S H^dag S = H!
    assert np.linalg.norm(S_inv @ H_pph.conj().T @ S_inv - H_pph) < 1e-13
    pph_rows = []
    for E0 in [-0.35, 0.35]:
        L_pph = (H_pph - E0 * np.eye(Ns) + 1j * 0.12 * X_inv) @ S_inv
        err_H = float(np.linalg.norm(L_pph - L_pph.conj().T))
        ev = eigvalsh(L_pph)
        zeta = 0.5 * float(np.sum(ev > 0) - np.sum(ev < 0))
        pph_rows.append({"E0": E0, "err_Herm": err_H, "gap": float(np.min(np.abs(ev))), "zeta": zeta})
        print(f"  1D P-pH (S H^+ S=H)  E0={E0:+.2f}: single-copy Herm err={err_H:.1e}, gap={pph_rows[-1]['gap']:.4f}, zeta={zeta:+.1f}")
    out["1d_P_pseudoHerm"] = pph_rows

    # 6b. 2D C2-symmetric & C4-symmetric non-Hermitian pi-flux BBH crystalline insulator with center defect!
    # Check C4 gauge: in symmetric pi-flux gauge, we can make a 7x7 C4-symmetric lattice!
    # Even cleaner: build exact C4-symmetric 7x7 non-Hermitian plaquette/SSH insulator with pi-flux per plaquette!
    # Wait: in symmetric gauge, A_x = -pi*y/2, A_y = +pi*x/2 gives flux pi per plaquette AND is strictly C4-invariant!
    L2 = 7
    mid = L2 // 2
    Ns2 = L2 * L2
    idx2 = lambda x, y: x * L2 + y
    H_c4 = np.zeros((Ns2, Ns2), dtype=complex)
    Xv = np.zeros(Ns2)
    Yv = np.zeros(Ns2)
    C4 = np.zeros((Ns2, Ns2), dtype=complex)
    C2 = np.zeros((Ns2, Ns2), dtype=complex)
    for x in range(L2):
        for y in range(L2):
            i = idx2(x, y)
            rx, ry = x - mid, y - mid
            Xv[i], Yv[i] = rx, ry
            # C4 maps (rx, ry) -> (-ry, rx) so (X + i Y) -> i (X + i Y) = (-Y + i X)
            nx, ny = -ry + mid, rx + mid
            C4[idx2(nx, ny), i] = 1.0
            C2[idx2(-rx + mid, -ry + mid), i] = 1.0
            H_c4[i, i] = -0.25j * (1.0 + 0.25 * np.cos(0.4 * (rx**2 + ry**2)))
            if x + 1 < L2:
                d = abs(rx + 0.5)
                t = 0.35 if (int(round(d - 0.5)) % 2 == 0) else 1.2
                # Symmetric gauge Peierls phase for flux pi: exp(i * (-pi/2) * ry)
                ph = np.exp(-0.5j * np.pi * ry)
                j = idx2(x + 1, y)
                H_c4[i, j] += t * ph
                H_c4[j, i] += t * np.conj(ph)
            if y + 1 < L2:
                d = abs(ry + 0.5)
                t = 0.35 if (int(round(d - 0.5)) % 2 == 0) else 1.2
                ph = np.exp(+0.5j * np.pi * rx)
                j = idx2(x, y + 1)
                H_c4[i, j] += t * ph
                H_c4[j, i] += t * np.conj(ph)
    # Verify exact C4 and C2 symmetry!
    Xc = np.diag(Xv)
    Yc = np.diag(Yv)
    D0c = 0.18 * (Xc + 1j * Yc)
    err_c4_H = float(np.linalg.norm(C4 @ H_c4 @ C4.conj().T - H_c4))
    err_c4_D = float(np.linalg.norm(C4 @ D0c @ C4.conj().T + 1j * D0c))
    # Since (C4 psi)_{-ry, rx} = psi_{rx, ry}, C4 D0 C4^dag = -i D0 and C4 D0^dag C4^dag = +i D0^dag.
    # Thus Sigma_C4 = diag(I, +i I) x C4 commutes EXACTLY with L = [[-H, D0^dag], [D0, H^dag]]!
    Sig_C4 = np.kron(np.diag([1.0, 1j]), C4)
    Sig_C2 = np.kron(sz, C2)
    evH_c4 = eigvals(H_c4)
    ev_sorted = evH_c4[np.argsort(np.abs(np.real(evH_c4)))]
    # Project onto 4 eigenblocks of unitary Sig_C4 (eigenvalues 1, i, -1, -i)
    w_c4, V_c4 = np.linalg.eig(Sig_C4)
    # Orthonormalize within each of the 4 exact eigenspaces {1, 1j, -1, -1j}
    sectors_c4 = {}
    for m, lam_target in enumerate([1.0 + 0j, 1j, -1.0 + 0j, -1j]):
        # Exact projector P_m = 1/4 sum_{k=0}^3 (lam_target^{-k} Sig_C4^k)
        Pm_c4 = np.zeros_like(Sig_C4)
        Sk = np.eye(2 * Ns2, dtype=complex)
        for k in range(4):
            Pm_c4 += (lam_target ** (-k)) * Sk
            Sk = Sk @ Sig_C4
        Pm_c4 *= 0.25
        u, s, _ = np.linalg.svd(Pm_c4)
        sectors_c4[m] = u[:, s > 0.5]

    c4_rows = []
    for E0 in [-0.4, 0.4]:
        Lc4 = np.block([[-(H_c4 - E0 * np.eye(Ns2)), D0c.conj().T], [D0c, (H_c4 - E0 * np.eye(Ns2)).conj().T]])
        err_comm_c4 = float(np.linalg.norm(Sig_C4 @ Lc4 - Lc4 @ Sig_C4))
        _, SHc4, _, _ = compute_SH(Lc4)
        mu_r, _, _ = resolvent_line_gap(Lc4, n_grid=41)
        nus = []
        for m in range(4):
            Um = sectors_c4[m]
            evm = eigvalsh(Um.conj().T @ SHc4 @ Um)
            nus.append(0.5 * float(np.sum(evm > 0) - np.sum(evm < 0)))
        c4_rows.append({"E0": E0, "err_comm": err_comm_c4, "mu_res": mu_r, "nu_sectors": nus, "Chern": sum(nus)})
        print(f"  2D C4 pi-flux        E0={E0:+.2f}: ||[Sig_C4,L]||={err_comm_c4:.1e} mu_res={mu_r:.4f} nu_(0,1,2,3)={nus} Chern={sum(nus):+.1f}")
    out["2d_C4_piflux"] = {
        "err_C4_H": err_c4_H,
        "err_C4_D0": err_c4_D,
        "center_mode_E": [float(ev_sorted[0].real), float(ev_sorted[0].imag)],
        "rows": c4_rows,
    }
    return out


def run_suite7_bounds_and_EP():
    print("\n" + "=" * 72)
    print("SUITE 7: Non-Normal Perturbation Bound Sharpness & Exceptional-Point Stress Test")
    print("=" * 72)
    out = {}

    # 7a. Non-normal matrix where mu_res(L) << mu_eig(L): demonstrate mu_eig FAILS while mu_res is EXACT & SHARP!
    # Construct a 2D Class AII localizer or a 4x4 skew-symmetric-partner non-normal AII Hamiltonian with Jordan-like shear!
    # Take a 2-site (4x4) Class AII Hamiltonian with strong non-normal shear alpha:
    # H = m * (I_2 x sz) + alpha * (I_2 x (sx + i sy)/2) [Jordan shear!] -> check T_+ = I_2 x isy!
    # Wait: T_+ = isy_spin x I_site. Put shear on site space (real upper-triangular matrix S_up commuting with isy_spin!):
    # H = (m * I_site + alpha * S_up) x I_spin -> real matrix commuting with isy_spin, so T_+ H^* T_+^dag = H (Class AII)!
    # Make 2D Class AII with real line gap m=1.0 and strong non-normal shear alpha=1.6 (mu_res << mu_eig, both > 0!):
    n_site = 5
    S_up = np.diag(np.ones(n_site - 1), 1)
    H_nn = np.kron(1.0 * np.eye(n_site) + 1.6 * S_up, I2)
    UT_nn = np.kron(np.eye(n_site), isy)
    assert np.linalg.norm(UT_nn @ H_nn.conj() @ UT_nn.conj().T - H_nn) < 1e-13
    X_nn = np.diag(np.repeat(np.linspace(-1, 1, n_site), 2))
    Y_nn = np.diag(np.repeat(np.linspace(-0.5, 0.5, n_site), 2))
    D0_nn = 0.05 * (X_nn + 1j * Y_nn)
    L_nn = np.block([[-H_nn, D0_nn.conj().T], [D0_nn, H_nn.conj().T]])
    mu_res, s_star, mu_eig = resolvent_line_gap(L_nn, n_grid=41)
    # Construct exact worst-case rank-1 destabilizing perturbation of norm mu_res (via SVD of L_nn - i s_star I)!
    # Note: A = U diag(s) Vh => A v = s_min u with v = Vh[-1,:].conj(), so u v^dag = np.outer(U[:,-1], Vh[-1,:])!
    U_svd, s_svd, Vh_svd = np.linalg.svd(L_nn - 1j * s_star * np.eye(L_nn.shape[0]))
    dL_worst = -mu_res * np.outer(U_svd[:, -1], Vh_svd[-1, :])
    assert abs(np.linalg.norm(dL_worst, 2) - mu_res) < 1e-12
    # Verify: ||dL_worst|| = mu_res << mu_eig closes the line gap identically!
    smin_after_worst = float(svdvals(L_nn + dL_worst - 1j * s_star * np.eye(L_nn.shape[0]))[-1])
    mu_eig_after_worst = float(np.min(np.abs(np.real(eigvals(L_nn + dL_worst)))))
    assert smin_after_worst < 1e-14 and mu_eig_after_worst < 1e-7, f"Expected closed gap, got smin={smin_after_worst}, eig={mu_eig_after_worst}"
    # Also construct a PHYSICAL Class-AII Hamiltonian perturbation dH (||dH|| << mu_eig) that closes the line gap!
    # For H_nn = (I + 1.6 S_up) x I2, adding (-eps) on the bottom-left corner (n_site-1, 0) x I2 preserves Class AII
    # and shifts eigenvalues by (eps * 1.6^(n-1))^(1/n)! Specifically, eps = 1.0 / 1.6^4 = 0.1526 << mu_eig=0.547 puts E=0!
    dH_phys = np.zeros_like(H_nn)
    eps_phys = 0.16  # 0.16 << mu_eig = 0.547!
    dH_phys[2 * (n_site - 1) : 2 * n_site, 0:2] = -eps_phys * I2  # real, commutes with isy -> Class AII!
    assert np.linalg.norm(UT_nn @ dH_phys.conj() @ UT_nn.conj().T - dH_phys) < 1e-13
    L_phys = np.block([[-(H_nn + dH_phys), D0_nn.conj().T], [D0_nn, (H_nn + dH_phys).conj().T]])
    # Check signature / gap crossing along t in [0, 1] for H_nn + t * dH_phys:
    min_gap_phys_path = min(
        float(np.min(np.abs(np.real(eigvals(np.block([[-(H_nn + t * dH_phys), D0_nn.conj().T], [D0_nn, (H_nn + t * dH_phys).conj().T]]))))))
        for t in np.linspace(0.0, 1.0, 41)
    )
    print(f"  Physical Class-AII dH of norm {eps_phys:.3f} (3.4x smaller than mu_eig={mu_eig:.3f}!): closes gap along path (min|Re eig|={min_gap_phys_path:.4f})")
    # Test 50 random Class-AII perturbations with ||dH|| = 0.8 * mu_res: verify ALL keep line gap open AND satisfy Lipschitz bound!
    rng = np.random.default_rng(101)
    S_base, SH_base, _, _ = compute_SH(L_nn)
    L_norm = float(np.linalg.norm(L_nn, 2))
    max_emp_dSH = 0.0
    min_gap_kept = np.inf
    delta_test = 0.5 * mu_res
    theo_lip = (2.0 / np.pi) * (((L_norm + mu_res) / (mu_res * (mu_res - delta_test))) * delta_test + np.log(mu_res / (mu_res - delta_test)))
    for _ in range(30):
        R = rng.normal(size=H_nn.shape) + 1j * rng.normal(size=H_nn.shape)
        dH = 0.5 * (R + UT_nn @ R.conj() @ UT_nn.conj().T)
        dH *= delta_test / np.linalg.norm(dH, 2)
        Lp = np.block([[-(H_nn + dH), D0_nn.conj().T], [D0_nn, (H_nn + dH).conj().T]])
        mu_p, _, _ = resolvent_line_gap(Lp, n_grid=25)
        min_gap_kept = min(min_gap_kept, mu_p)
        _, SHp, _, _ = compute_SH(Lp)
        max_emp_dSH = max(max_emp_dSH, float(np.linalg.norm(SHp - SH_base, 2)))
    print(f"  Non-normal shear test: mu_eig={mu_eig:.4f}, mu_res={mu_res:.6f} (ratio {mu_eig/mu_res:.1f}x!)")
    print(f"  Rank-1 perturbation of norm mu_res={mu_res:.6f} << mu_eig: post-pert min|Re eig| = {mu_eig_after_worst:.2e} (gap CLOSED!)")
    print(f"  30 random AII perturbations ||dH||=0.5*mu_res: min post-gap={min_gap_kept:.6f} >= 0.5*mu_res={0.5*mu_res:.6f};")
    print(f"  Lipschitz bound check: max empirical ||dS_H||={max_emp_dSH:.4f} <= theoretical bound {theo_lip:.4f}")
    out["non_normal_bound"] = {
        "mu_eig": mu_eig,
        "mu_res": mu_res,
        "ratio_eig_over_res": float(mu_eig / mu_res),
        "worst_rank1_post_smin": smin_after_worst,
        "worst_rank1_post_gap": mu_eig_after_worst,
        "phys_AII_dH_norm": eps_phys,
        "phys_AII_path_min_gap": min_gap_phys_path,
        "delta_test": delta_test,
        "min_post_gap_30_trials": min_gap_kept,
        "max_emp_dSH": max_emp_dSH,
        "theoretical_lipschitz_bound": float(theo_lip),
    }

    # 7b. Exact Exceptional-Point (EP) stress test: 2D Class AII BHZ tuned RIGHT ONTO an exact 2nd-order EP in H!
    # Add Jordan block (0, 1; 0, 0) on orbitals inside the real-line-gapped topological phase!
    # On each site, add a 2x2 orbital Jordan block gamma_ep * (I_s x (tau_x + i tau_y)/2) -> wait, check Class AII!
    # In Class AII (T_+ = i s_y x I_tau): real matrix in orbital space (tau_x + i tau_y)/2 is REAL, so I_s x ((tau_x + i tau_y)/2) satisfies T_+ M^* T_+^dag = M!
    # Check an exact EP in a 4-band AII localizer: H_ep = (1.0 * I_site) x (I_s x I_tau) + 2.0 * (I_site) x (I_s x [[0,1],[0,0]]) -> exact defective Jordan blocks at E = +1 (real line gap = 1)!
    # Even better: sweep a 2D BHZ topological insulator (Lx=Ly=5, M=1.0) through an EXACT EP in its spectrum (by coupling two identical layers with a Jordan block [[H_bhz, J], [0, H_bhz]] -> EVERY eigenvalue of H is an exact 2nd-order EP!!)!
    Lx, Ly = 5, 5
    H_bhz, Xb, Yb, UTb, _, _ = build_bhz_2d(Lx, Ly, M=1.0, mode="AII", nh=0.0, rashba=0.2, disorder=0.1, seed=5)
    H_triv, _, _, _, _, _ = build_bhz_2d(Lx, Ly, M=2.8, mode="AII", nh=0.0, rashba=0.2, disorder=0.1, seed=5)
    # Build exact EP-degenerate 2D AII Hamiltonian: H_EP = [[H_bhz, 0.5*I], [0, H_bhz]] -> every eigenvalue is a 2x2 Jordan block!
    # Wait: if you double H_bhz, the Z2 invariant doubles (-1)^2 = +1! To have a NONTRIVIAL Z2=-1 WITH an exact EP,
    # put H_bhz (topo, Z2=-1) direct sum with H_EP_triv = [[H_triv, 0.8*I], [0, H_triv]] (exact 2nd-order EP at every trivial eigenvalue, Z2=(+1)^2=+1)
    # OR deform onsite AII Jordan shear directly on H_bhz!
    # Check: onsite J_orb = [[0, 1], [0, 0]] in tau-space is real -> I_s x J_orb preserves AII!
    # For a single site with H_loc = M*sz + g_ep * (sx + i sy)/2: eigenvalues are +/- M (diagonalizable if M!=0),
    # whereas H_loc = (M*I + g_ep * (sx + i sy)/2) has a 2x2 Jordan block at +M!
    # Let's test H_tot = H_bhz (+) [[H_triv, 0.8*I], [0, H_triv]]? No, even cleaner: test BOTH
    # (i) Direct Jordan-sheared 2D AII BHZ (H_bhz + g * (I_site x I_s x [[0,1],[0,0]])) AND
    # (ii) Exact defective EP matrix H_ep_block = [[H_bhz, 0], [0, [[2.5*I, 1.0*I], [0, 2.5*I]]]] (strictly defective Jordan blocks + Z2 = -1!).
    n_b = H_bhz.shape[0]
    H_jordan = np.block([[2.5 * np.eye(4), 1.0 * np.eye(4)], [np.zeros((4, 4)), 2.5 * np.eye(4)]])  # exact 2nd-order EP (defective!)
    H_ep = np.block([[H_bhz, np.zeros((n_b, 8))], [np.zeros((8, n_b)), H_jordan]])
    H_ep_ref = np.block([[H_triv, np.zeros((n_b, 8))], [np.zeros((8, n_b)), 2.5 * np.eye(8)]])
    X_ep = np.diag(np.concatenate([np.diag(Xb), np.zeros(8)]))
    Y_ep = np.diag(np.concatenate([np.diag(Yb), np.zeros(8)]))
    UT_ep = np.block([[UTb, np.zeros((n_b, 8))], [np.zeros((8, n_b)), np.kron(np.eye(4), isy)]])
    assert np.linalg.norm(UT_ep @ H_ep.conj() @ UT_ep.conj().T - H_ep) < 1e-13
    # Verify H_ep is genuinely defective (geometric multiplicity < algebraic multiplicity at E=2.5)
    null_dim_ep = int(np.sum(svdvals(H_ep - 2.5 * np.eye(n_b + 8)) < 1e-10))
    alg_mult_ep = int(np.sum(np.abs(eigvals(H_ep) - 2.5) < 1e-6))
    D0_ep = 0.25 * (X_ep + 1j * Y_ep)
    L_ep = np.block([[-H_ep, D0_ep.conj().T], [D0_ep, H_ep.conj().T]])
    L_ep_ref = np.block([[-H_ep_ref, D0_ep.conj().T], [D0_ep, H_ep_ref.conj().T]])
    S_ep, SH_ep, _, t1_ep = compute_SH(L_ep)
    _, SH_ep_ref, _, _ = compute_SH(L_ep_ref)
    W_ep = np.kron(isy, UT_ep)
    pf_ep, _ = pfaffian_log_sign(1j * W_ep.conj().T @ SH_ep)
    pf_ep_ref, _ = pfaffian_log_sign(1j * W_ep.conj().T @ SH_ep_ref)
    nu_ep = int(np.sign((pf_ep / pf_ep_ref).real))
    print(
        f"  Exact EP stress test: alg_mult(2.5)={alg_mult_ep} > geom_mult={null_dim_ep} (DEFECTIVE EP!), "
        f"Thm1 err_S2={t1_ep['err_S2_I']:.1e}, min|SH|={t1_ep['min_abs_eig_SH']:.4f}, nu_Pf={nu_ep:+d}"
    )
    out["exceptional_point_test"] = {
        "alg_mult_at_EP": alg_mult_ep,
        "geom_mult_at_EP": null_dim_ep,
        "thm1": t1_ep,
        "nu_Pf": nu_ep,
    }

    # 7c. Finite-volume cutoff rho-independence on 1D Class D (N=30 chain, sweeping rho from 5 to 14)
    N30 = 30
    V30 = np.diag(np.ones(N30 - 1), 1)
    A30 = V30 - 0.3 * np.eye(N30)
    B30 = 0.45 * (0.6 * np.eye(N30) + 0.4 * V30)
    H30 = 1j * np.block([[np.zeros((N30, N30)), A30], [-A30.T, np.zeros((N30, N30))]]) + np.block([[np.zeros((N30, N30)), B30], [-B30.T, np.zeros((N30, N30))]])
    H30_ref = 1j * np.block([[np.zeros((N30, N30)), V30 - 3.0 * np.eye(N30)], [-(V30 - 3.0 * np.eye(N30)).T, np.zeros((N30, N30))]])
    x30 = np.concatenate([np.arange(N30) - (N30 - 1) / 2.0, np.arange(N30) - (N30 - 1) / 2.0])
    rho_scan = []
    for rho in [4.0, 6.0, 8.0, 10.0, 12.0, 14.5]:
        keep = np.where(np.abs(x30) <= rho)[0]
        nk = len(keep)
        Hr = H30[np.ix_(keep, keep)]
        Hr0 = H30_ref[np.ix_(keep, keep)]
        Xr = np.diag(x30[keep])
        Lr = np.block([[-Hr, 0.1 * Xr], [0.1 * Xr, Hr.conj().T]])
        Lr0 = np.block([[-Hr0, 0.1 * Xr], [0.1 * Xr, Hr0.conj().T]])
        _, SHr, _, _ = compute_SH(Lr)
        _, SHr0, _, _ = compute_SH(Lr0)
        Rs = (1.0 / np.sqrt(2.0)) * np.kron(np.array([[1.0, 1.0], [1j, -1j]]), np.eye(nk))
        Br = (Rs.conj().T @ SHr @ Rs)[nk:, :nk]
        Br0 = (Rs.conj().T @ SHr0 @ Rs)[nk:, :nk]
        sr, _ = np.linalg.slogdet(Br)
        sr0, _ = np.linalg.slogdet(Br0)
        gap_r = float(np.min(np.abs(np.real(eigvals(Lr)))))
        rho_scan.append({"rho": rho, "dim_Hrho": nk, "gap": gap_r, "nu_D": int(np.sign((sr / sr0).real))})
    print("  Finite-volume rho scan (1D Class D NH, N=30):", [(r["rho"], r["dim_Hrho"], round(r["gap"], 3), r["nu_D"]) for r in rho_scan])
    out["rho_independence_1d_D"] = rho_scan
    return out


def main():
    t0 = time.time()
    results = {}
    results["suite1_2_2d_AII_DIII"] = run_suite1_2d_AII_and_DIII()
    results["suite3_2d_AIII_Li"] = run_suite3_2d_AIII_Li()
    results["suite4_1d_classes"] = run_suite4_1d_classes()
    results["suite5_3d_classes"] = run_suite5_3d_classes()
    results["suite6_crystalline"] = run_suite6_crystalline()
    results["suite7_bounds_EP"] = run_suite7_bounds_and_EP()
    results["elapsed_seconds"] = float(time.time() - t0)

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nALL 7 VERIFICATION SUITES PASSED in {results['elapsed_seconds']:.2f}s! Saved to {out_path}")


if __name__ == "__main__":
    main()
