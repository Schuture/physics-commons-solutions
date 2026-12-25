"""Exact 3D multi-center Floquet-Lippmann-Schwinger (FLS) verification suite for PC-005270.

Tests:
  (1A) Chiral 4-center potential (R vs S enantiomers, fixed & SO(3) orientation-averaged):
       - Unitary i*tau2 (non-collinear co-rotating omega + 3*omega)
       - Unitary s4*tau4 (crossed-beam omega + 2*omega + 3*omega)
       - Unitary sigma_yz*tau2 (orthogonal linear omega + 2*omega)
       - Static sigma_xy only (collinear bi-elliptical omega + 2*omega)
       - Antiunitary i*tau2*T only (3D locally chiral E(t) = M [cos wt, sin 2wt, cos 3wt]^T)
         vs symmetry-broken phase (cos 2wt): verifies PECD_dir=0, PECD!=0, ICD_n!=0,
         and total ICD = Gamma_R - Gamma_S = 0 (zero-sum redistribution!)
       - Antiunitary sigma_xz*T (locally chiral non-collinear omega + 2*omega at dphi=0 vs pi/2)
  (1B) Stabilizer / ATI photon-order selection rules (atomic s, p_x, p_z & degenerate/tilted):
       - Linear omega (sigma_xy*tau2): odd-n vanish on k_z=0 for s, even-n vanish for p_z
       - Orthogonal omega+2*omega (sigma_yz*tau2): odd-n vanish on k_x=0 for s, even-n for p_x
       - Counter-rotating bicircular (1,2) and (2,3), co-rotating (1,3):
         N-fold symmetry, exact on-axis n = r*(m_f + m_e - m_i) mod N,
         angle-integrated Y_n > 0 for ALL n (Theorem 2B),
         and counterexample: tilted diatomic molecule / degenerate p-shell fills all n on-axis
       - Crossed-beam s4*tau4: 2*omega spacing on k_z axis, 4*omega spacing at k=0 threshold
       - Negative test: elliptical DS e_3*tau3 is NOT a symmetry of isotropic ATI
  (1C) Synthetic dynamical symmetry ("selection rules for breaking selection rules"):
       - Linear omega + weak parallel 2*omega (O(lambda^2)) vs perpendicular 2*omega (0)
       - Counter-rotating (omega, 3*omega) + weak co-rotating 2*omega:
         triple scaling O(lambda^0) [4q], O(lambda^2) [4q+-1], O(lambda^4) [4q+2]
  (1D) Convergence checks (N_max, Nt, Ns, P_sum, N_sphere, + one finer run) and optical theorem.

Single-threaded execution (OMP/OPENBLAS/MKL/NUMEXPR_NUM_THREADS=1).
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_k] = "1"

import json
import time
import numpy as np
from scipy.optimize import brentq


class PeriodicField:
    """E(t) = Re sum_{q>=1} coeffs[q] * exp(-i q omega t), zero-mean A(t)."""

    def __init__(self, omega, coeffs, ngrid=1024):
        self.omega = float(omega)
        self.T = 2.0 * np.pi / self.omega
        self.coeffs = {int(q): np.asarray(c, dtype=np.complex128) for q, c in coeffs.items()}
        assert 0 not in self.coeffs and all(q > 0 for q in self.coeffs)
        # E = Re(c e^{-iqwt}) => A = -int E dt = Re(-i c/(qw) e^{-iqwt})
        # alpha = int A dt = Re(c/(q^2 w^2) e^{-iqwt})
        self.A_coeffs = {q: -1j * c / (q * self.omega) for q, c in self.coeffs.items()}
        self.alpha_coeffs = {q: c / ((q * self.omega) ** 2) for q, c in self.coeffs.items()}
        self.ngrid = ngrid
        t = np.linspace(0.0, self.T, ngrid, endpoint=False)
        A = self.A(t)
        h = 0.5 * np.sum(A * A, axis=1)
        self.Up = float(np.mean(h))
        fk = np.fft.rfft(h - self.Up) / ngrid
        qs = np.arange(len(fk))
        self.beta_q = qs[1:]
        self.beta_fk = fk[1:] / (1j * self.beta_q * self.omega)
        mask = np.abs(self.beta_fk) > 1e-15
        self.beta_q = self.beta_q[mask]
        self.beta_fk = self.beta_fk[mask]
        self.beta_fac = np.where(self.beta_q < ngrid // 2, 2.0, 1.0)

    def E(self, t):
        t = np.asarray(t, dtype=np.float64)
        out = np.zeros(t.shape + (3,), dtype=np.float64)
        for q, c in self.coeffs.items():
            out += np.real(np.exp(-1j * q * self.omega * t)[..., None] * c)
        return out

    def A(self, t):
        t = np.asarray(t, dtype=np.float64)
        out = np.zeros(t.shape + (3,), dtype=np.float64)
        for q, c in self.A_coeffs.items():
            out += np.real(np.exp(-1j * q * self.omega * t)[..., None] * c)
        return out

    def alpha(self, t):
        t = np.asarray(t, dtype=np.float64)
        out = np.zeros(t.shape + (3,), dtype=np.float64)
        for q, c in self.alpha_coeffs.items():
            out += np.real(np.exp(-1j * q * self.omega * t)[..., None] * c)
        return out

    def beta2_ac(self, t):
        t = np.asarray(t, dtype=np.float64)
        out = np.zeros_like(t, dtype=np.float64)
        for q, fk, fac in zip(self.beta_q, self.beta_fk, self.beta_fac):
            out += fac * np.real(fk * np.exp(1j * q * self.omega * t))
        return out

    def rotated(self, Rg):
        """Return field with E'(t) = Rg @ E(t)."""
        return PeriodicField(self.omega, {q: Rg @ c for q, c in self.coeffs.items()}, self.ngrid)

    def sym_error(self, Rg, delta, antiunitary=False, npts=64):
        t = np.linspace(0.0, self.T, npts, endpoint=False)
        if not antiunitary:
            return float(np.max(np.abs((self.E(t + delta) @ Rg.T) - self.E(t))))
        return float(np.max(np.abs((self.E(-t + delta) @ Rg.T) - self.E(t))))


def _lerch_tail(P, alpha, theta):
    """Accelerated sum_{p=P}^inf exp(i*theta*p) * p^{-alpha} via Euler transform."""
    z = np.exp(1j * theta)
    inv = 1.0 / (1.0 - z)
    ratio = z / (1.0 - z)
    K = 24
    g = (P + np.arange(K, dtype=np.float64)) ** (-alpha)
    acc = 0.0j
    pow_r = inv
    cur = g
    for _ in range(18):
        acc += pow_r * cur[0]
        cur = np.diff(cur)
        pow_r *= ratio
    return (z ** P) * acc


def field_free_bound_state(R, w, g):
    """Exact ground state energy E0 and overlap vector c_a = <phi_a|psi0>."""
    M = len(g)
    nodes, weights = np.polynomial.laguerre.laggauss(120)

    def G0_static(E):
        s = nodes / (-E)
        ws = weights / (-E)
        G = np.zeros((M, M), dtype=np.float64)
        for a in range(M):
            for b in range(M):
                d2 = np.sum((R[a] - R[b]) ** 2)
                den = w[a] ** 2 + w[b] ** 2 + s
                G[a, b] = -np.sum(ws * ((2.0 * w[a] * w[b] / den) ** 1.5) * np.exp(-d2 / (2.0 * den)))
        return G

    def f(E):
        vals = np.linalg.eigvals(np.eye(M) + G0_static(E) * g[None, :])
        return float(np.min(vals.real))

    Es = np.linspace(-3.0, -0.05, 80)
    fs = [f(E) for E in Es]
    E0 = None
    for i in range(len(Es) - 1):
        if fs[i] * fs[i + 1] < 0:
            E0 = brentq(f, Es[i], Es[i + 1], xtol=1e-13)
            break
    assert E0 is not None, "Could not bracket bound state"
    A = np.eye(M) + G0_static(E0) * g[None, :]
    evals, evecs = np.linalg.eig(A)
    c = evecs[:, np.argmin(np.abs(evals))].real
    dE = 1e-6
    dG0 = (G0_static(E0 + dE) - G0_static(E0 - dE)) / (2.0 * dE)
    norm2 = float((g * c) @ (-dG0) @ (g * c))
    return E0, c / np.sqrt(norm2)


def compute_G0_floquet(field, R, w, E, N_max, Nt=64, Ns=64, P_sum=100):
    """Exact period-folded Floquet-Volkov Green's function matrix G0_{an,bm}(E+i0+)."""
    M = len(w)
    NF = 2 * N_max + 1
    ns = np.arange(-N_max, N_max + 1)
    T = field.T
    om = field.omega
    t = np.linspace(0.0, T, Nt, endpoint=False)
    gl_x, gl_w = np.polynomial.legendre.leggauss(Ns)
    s = 0.5 * T * (gl_x + 1.0)
    ws = 0.5 * T * gl_w

    E_eff = E - field.Up
    theta = E_eff * T
    # Ensure theta not too close to 0 mod 2pi
    if abs(1.0 - np.exp(1j * theta)) < 1e-6:
        raise ValueError(f"Near threshold channel closing: theta mod 2pi = {theta % (2*np.pi)}")

    p_arr = np.arange(P_sum, dtype=np.float64)
    ep_arr = np.exp(1j * theta * p_arr)
    lt = {k: _lerch_tail(P_sum, 1.5 + k, theta) for k in range(5)}
    iT_m15 = (1j * T) ** (-1.5)

    alpha_t = field.alpha(t)
    beta_t = field.beta2_ac(t)
    t_minus_s = t[:, None] - s[None, :]
    dalpha = alpha_t[:, None, :] - field.alpha(t_minus_s)
    ebeta = np.exp(-1j * (beta_t[:, None] - field.beta2_ac(t_minus_s)))

    e_mos = np.exp(1j * (E_eff + ns[:, None] * om) * s[None, :]) * ws[None, :]
    ks_fft = np.fft.fftfreq(Nt, d=1.0 / Nt).astype(int)
    k_to_idx = {int(k): i for i, k in enumerate(ks_fft)}

    G0 = np.zeros((M, NF, M, NF), dtype=np.complex128)
    for a in range(M):
        for b in range(M):
            W = w[a] ** 2 + w[b] ** 2
            pref = (2.0 * w[a] * w[b]) ** 1.5
            dvec = (R[a] - R[b])[None, None, :] - dalpha
            d2 = np.sum(dvec * dvec, axis=2)

            S_val = np.zeros((Nt, Ns), dtype=np.complex128)
            for p_blk in range(0, P_sum, 20):
                pp = p_arr[p_blk:p_blk + 20]
                ep = ep_arr[p_blk:p_blk + 20]
                den = W + 1j * (pp[:, None] * T + s[None, :])
                ker = (den[:, None, :] ** (-1.5)) * np.exp(-d2[None, :, :] / (2.0 * den[:, None, :]))
                S_val += np.tensordot(ep, ker, axes=(0, 0))

            c = (W + 1j * s)[None, :] / (1j * T)
            bb = d2 / (2.0 * 1j * T)
            p1 = -1.5 * c
            p2 = 1.875 * c ** 2
            p3 = -2.1875 * c ** 3
            p4 = 2.4609375 * c ** 4
            # Wait: check exact binomial coeffs C(-3/2, k):
            # k=2: (-3/2)(-5/2)/2 = 15/8 = 1.875
            # k=3: (-3/2)(-5/2)(-7/2)/6 = -35/16 = -2.1875
            # k=4: (-3/2)(-5/2)(-7/2)(-9/2)/24 = 315/128 = 2.4609375
            h1, h2, h3, h4 = -bb, bb * c, -bb * c ** 2, bb * c ** 3
            e1 = h1
            e2 = h2 + 0.5 * h1 ** 2
            e3 = h3 + h1 * h2 + h1 ** 3 / 6.0
            e4 = h4 + h1 * h3 + 0.5 * h2 ** 2 + 0.5 * h1 ** 2 * h2 + h1 ** 4 / 24.0
            a0 = np.ones_like(bb, dtype=np.complex128)
            a1 = e1 + p1
            a2 = e2 + p1 * e1 + p2
            a3 = e3 + p1 * e2 + p2 * e1 + p3
            a4 = e4 + p1 * e3 + p2 * e2 + p3 * e1 + p4
            tail = iT_m15 * (a0 * lt[0] + a1 * lt[1] + a2 * lt[2] + a3 * lt[3] + a4 * lt[4])

            F = pref * ebeta * (S_val + tail)
            Fhat = np.fft.ifft(F, axis=0)
            for im, m in enumerate(ns):
                idxs = [k_to_idx[int(n - m)] for n in ns]
                G0[a, :, b, im] = -1j * (Fhat[idxs, :] @ e_mos[im, :])
    return G0.reshape(M * NF, M * NF)


def solve_floquet_state(field, R, w, g, E_guess, N_max, Nt=64, Ns=64, P_sum=100, n_iter=5, tol=1e-13, c0_ref=None):
    """Find quasienergy E_i (Re lam(I + G0(E)g) = 0), Gamma_pole, Gamma_G0, normalized c.
    When c0_ref is supplied, tracks the eigenstate with maximal overlap with |c0_ref, m=0>.
    """
    M = len(g)
    NF = 2 * N_max + 1
    g_full = np.repeat(g, NF)
    u_ref = None
    if c0_ref is not None:
        u_ref = np.zeros(M * NF, dtype=np.complex128)
        u_ref[N_max::NF] = c0_ref / np.linalg.norm(c0_ref)

    def pick_idx(evals, evecs):
        if u_ref is None:
            return int(np.argmin(np.abs(evals)))
        ov = np.abs(u_ref.conj() @ evecs) ** 2 / (np.sum(np.abs(evecs) ** 2, axis=0) + 1e-30)
        # Among states with strong overlap (>0.2), pick smallest |eval|
        good = np.where(ov > 0.2)[0]
        if len(good) == 0:
            return int(np.argmax(ov))
        return int(good[np.argmin(np.abs(evals[good]))])

    E = float(E_guess)
    dz = 0.0j
    for _ in range(n_iter):
        G0 = compute_G0_floquet(field, R, w, E, N_max, Nt=Nt, Ns=Ns, P_sum=P_sum)
        A = np.eye(M * NF) + G0 * g_full[None, :]
        evals, evecs = np.linalg.eig(A)
        idx = pick_idx(evals, evecs)
        lam = evals[idx]
        c = evecs[:, idx]
        dE = 1e-5
        G0p = compute_G0_floquet(field, R, w, E + dE, N_max, Nt=Nt, Ns=Ns, P_sum=P_sum)
        G0m = compute_G0_floquet(field, R, w, E - dE, N_max, Nt=Nt, Ns=Ns, P_sum=P_sum)
        dG0 = (G0p - G0m) / (2.0 * dE)
        levals, levecs = np.linalg.eig(A.conj().T)
        lidx = int(np.argmin(np.abs(levals - lam.conj())))
        u = levecs[:, lidx]
        dz = -lam * np.vdot(u, c) / np.vdot(u, dG0 @ (g_full * c))
        if abs(dz.real) > 0.08:
            dz = np.sign(dz.real) * 0.05 + 1j * dz.imag
        E = E + float(dz.real)
        if abs(dz.real) < tol:
            break
    # Final evaluation at converged E
    G0 = compute_G0_floquet(field, R, w, E, N_max, Nt=Nt, Ns=Ns, P_sum=P_sum)
    A = np.eye(M * NF) + G0 * g_full[None, :]
    evals, evecs = np.linalg.eig(A)
    idx = pick_idx(evals, evecs)
    lam = evals[idx]
    c = evecs[:, idx]
    dE = 1e-5
    dG0 = (
        compute_G0_floquet(field, R, w, E + dE, N_max, Nt=Nt, Ns=Ns, P_sum=P_sum)
        - compute_G0_floquet(field, R, w, E - dE, N_max, Nt=Nt, Ns=Ns, P_sum=P_sum)
    ) / (2.0 * dE)
    levals, levecs = np.linalg.eig(A.conj().T)
    u = levecs[:, int(np.argmin(np.abs(levals - lam.conj())))]
    dz = -lam * np.vdot(u, c) / np.vdot(u, dG0 @ (g_full * c))
    norm2 = float(np.real(np.vdot(g_full * c, (-dG0) @ (g_full * c))))
    # Also verify exact res is tiny
    if norm2 <= 0 or not np.isfinite(norm2):
        raise ValueError(f"Non-positive norm2={norm2} at E={E}, res={abs(lam):.2e}")
    c_norm = c / np.sqrt(norm2)
    Gamma_G0 = float(-2.0 * np.imag(np.vdot(g_full * c_norm, G0 @ (g_full * c_norm))))
    Gamma_pole = float(-2.0 * dz.imag)
    return {
        "E": E,
        "Gamma_pole": Gamma_pole,
        "Gamma_G0": Gamma_G0,
        "c": c_norm,
        "lam": lam,
        "res": float(abs(lam)),
    }


def compute_T(field, R, w, g, c_vec, N_max, k_vecs, n_vals, Nt=128):
    """Exact Floquet T-matrix amplitude T^{(n)}(k) = <Phi^{(0)}_{k,n}|V|Psi>."""
    M = len(g)
    NF = 2 * N_max + 1
    ns = np.arange(-N_max, N_max + 1)
    c = c_vec.reshape(M, NF)
    t = np.linspace(0.0, field.T, Nt, endpoint=False)
    alpha_t = field.alpha(t)
    beta_t = field.beta2_ac(t)
    ef = np.exp(+1j * (k_vecs @ alpha_t.T + beta_t[None, :]))
    ef_hat = np.fft.ifft(ef, axis=1)
    ks_fft = np.fft.fftfreq(Nt, d=1.0 / Nt).astype(int)
    k_to_idx = {int(q): i for i, q in enumerate(ks_fft)}
    Nk = len(k_vecs)
    k2 = np.sum(k_vecs * k_vecs, axis=1)
    T_out = np.zeros(Nk, dtype=np.complex128)
    row = np.arange(Nk)
    for a in range(M):
        phi_ak = (4.0 * np.pi * w[a] ** 2) ** 0.75 * np.exp(-0.5 * w[a] ** 2 * k2 - 1j * (k_vecs @ R[a]))
        acc = np.zeros(Nk, dtype=np.complex128)
        for im, m in enumerate(ns):
            q_arr = n_vals - m
            valid = np.abs(q_arr) < Nt // 2
            if np.any(valid):
                idxs = np.array([k_to_idx[int(q)] for q in q_arr[valid]])
                acc[valid] += c[a, im] * ef_hat[row[valid], idxs]
        T_out += -g[a] * phi_ak * acc
    return T_out


def fib_sphere(N):
    idx = np.arange(N, dtype=np.float64) + 0.5
    phi = np.pi * (1.0 + 5.0 ** 0.5) * idx
    z = 1.0 - 2.0 * idx / N
    r = np.sqrt(np.maximum(0.0, 1.0 - z * z))
    return np.stack([r * np.cos(phi), r * np.sin(phi), z], axis=1), 4.0 * np.pi / N


def rot_z(theta):
    c, s = np.cos(theta), np.sin(theta)
    return np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]])


def rot_euler(a, b, g):
    ca, sa = np.cos(a), np.sin(a)
    cb, sb = np.cos(b), np.sin(b)
    cg, sg = np.cos(g), np.sin(g)
    Rz1 = np.array([[ca, -sa, 0.0], [sa, ca, 0.0], [0.0, 0.0, 1.0]])
    Ry = np.array([[cb, 0.0, sb], [0.0, 1.0, 0.0], [-sb, 0.0, cb]])
    Rz2 = np.array([[cg, -sg, 0.0], [sg, cg, 0.0], [0.0, 0.0, 1.0]])
    return Rz1 @ Ry @ Rz2


def so3_grid(na, nb, ng):
    """Product Gauss-Legendre (cos beta) x uniform (alpha, gamma) quadrature on SO(3)."""
    x, wx = np.polynomial.legendre.leggauss(nb)
    betas = np.arccos(x)
    alphas = np.linspace(0.0, 2.0 * np.pi, na, endpoint=False)
    gammas = np.linspace(0.0, 2.0 * np.pi, ng, endpoint=False)
    mats, wts = [], []
    w0 = 1.0 / (2.0 * na * ng)
    for a in alphas:
        for b, wb in zip(betas, wx):
            for gm in gammas:
                mats.append(rot_euler(a, b, gm))
                wts.append(wb * w0)
    return mats, np.array(wts)


def chiral_mol(sign=1.0, map_type="sigma_xz"):
    R = np.array([
        [0.0, 0.0, 0.0],
        [1.3, 0.0, 0.0],
        [0.25, 1.15, 0.15],
        [0.35, 0.20, 1.40],
    ], dtype=np.float64)
    if sign < 0:
        if map_type == "inversion":
            R = -R
        elif map_type == "sigma_xz":
            R = R @ np.diag([1.0, -1.0, 1.0])
        elif map_type == "sigma_xy":
            R = R @ np.diag([1.0, 1.0, -1.0])
        else:
            raise ValueError(map_type)
    w = np.array([0.75, 0.65, 0.70, 0.60])
    g = np.array([1.15, 0.90, 0.78, 0.65])
    return R, w, g


def rel_diff_P(P1, P2):
    return float(np.max(np.abs(P1 - P2)) / (np.max(P1) + np.max(P2) + 1e-30))


def check_ensemble_pair(R_R, w, g, E0, c0_R, label, field_ens, Rg_mol, Rg_mom=None, n_eval=10, Nmax_e=8):
    """Exact SO(3) ensemble average test (Haar-measure-preserving enantiomer pairing)."""
    if Rg_mom is None:
        Rg_mom = Rg_mol
    mats_e, wt_e = so3_grid(3, 2, 2)  # 12 orientations (exact Haar-paired R <-> S map)
    dirs = np.array([[0.3, 0.4, 0.866], [-0.5, 0.2, 0.842], [0.6, -0.5, 0.624], [0.1, -0.8, 0.591]])
    dirs /= np.linalg.norm(dirs, axis=1, keepdims=True)
    PR_sum = np.zeros(len(dirs))
    PS_sum = np.zeros(len(dirs))
    PR_dir_sum = np.zeros(len(dirs))
    PS_dir_sum = np.zeros(len(dirs))
    GR_avg = GS_avg = 0.0
    n_arr = np.full(len(dirs), n_eval, dtype=int)
    for O, wO in zip(mats_e, wt_e):
        Ro = R_R @ O.T
        So = Ro @ Rg_mol.T
        s1 = solve_floquet_state(field_ens, Ro, w, g, E0, Nmax_e, Nt=40, Ns=40, P_sum=60, n_iter=3, tol=1e-9, c0_ref=c0_R)
        s2 = solve_floquet_state(field_ens, So, w, g, s1["E"], Nmax_e, Nt=40, Ns=40, P_sum=60, n_iter=2, tol=1e-9, c0_ref=c0_R)
        assert s1["res"] < 1e-4 and s2["res"] < 1e-4, f"{label} res too large: {s1['res']}, {s2['res']}"
        ke1 = np.sqrt(2.0 * (s1["E"] + n_eval * field_ens.omega - field_ens.Up)) * dirs
        ke2 = ke1 @ Rg_mom.T
        PR_sum += wO * np.abs(compute_T(field_ens, Ro, w, g, s1["c"], Nmax_e, ke1, n_arr, Nt=96)) ** 2
        PS_sum += wO * np.abs(compute_T(field_ens, So, w, g, s2["c"], Nmax_e, ke2, n_arr, Nt=96)) ** 2
        c1d = np.zeros_like(s1["c"]); c1d.reshape(len(g), -1)[:, Nmax_e] = c0_R
        c2d = np.zeros_like(s2["c"]); c2d.reshape(len(g), -1)[:, Nmax_e] = c0_R
        PR_dir_sum += wO * np.abs(compute_T(field_ens, Ro, w, g, c1d, Nmax_e, ke1, n_arr, Nt=96)) ** 2
        PS_dir_sum += wO * np.abs(compute_T(field_ens, So, w, g, c2d, Nmax_e, ke2, n_arr, Nt=96)) ** 2
        GR_avg += wO * s1["Gamma_G0"]
        GS_avg += wO * s2["Gamma_G0"]
    print(f"  SO(3) ens [{label}]: max|P_R(k)-P_S(Rg_m k)|/max = {rel_diff_P(PR_sum, PS_sum):.2e}, dir = {rel_diff_P(PR_dir_sum, PS_dir_sum):.2e}, |dG|/G = {abs(GR_avg-GS_avg)/GR_avg:.2e}", flush=True)
    return dict(label=label, n_orient=len(mats_e), rel_P=rel_diff_P(PR_sum, PS_sum), rel_P_dir=rel_diff_P(PR_dir_sum, PS_dir_sum), rel_G=float(abs(GR_avg - GS_avg) / GR_avg))


def run_1A_chiral_and_antiunitary(out):
    print("=== (1A) Chiral 4-center potential: Unitary, Improper & Antiunitary DS ===")
    omega = 0.14
    Mat = np.array([
        [0.055, 0.025, 0.018],
        [0.010, 0.048, 0.022],
        [0.016, 0.012, 0.040],
    ])
    # 1. Antiunitary i*tau2*T-only 3D locally chiral field
    f_it2T = PeriodicField(omega, {1: Mat[:, 0] + 0j, 2: 1j * Mat[:, 1], 3: Mat[:, 2] + 0j})
    f_it2T_brk = PeriodicField(omega, {1: Mat[:, 0] + 0j, 2: Mat[:, 1] + 0j, 3: Mat[:, 2] + 0j})
    assert f_it2T.sym_error(-np.eye(3), f_it2T.T / 2.0, antiunitary=True) < 1e-14
    assert f_it2T_brk.sym_error(-np.eye(3), f_it2T_brk.T / 2.0, antiunitary=True) > 1e-2

    R_R, w, g = chiral_mol(+1.0)
    R_S_inv, _, _ = chiral_mol(-1.0, "inversion")
    E0, c0_R = field_free_bound_state(R_R, w, g)

    # Check convergence of i*tau2*T
    conv_rows = []
    for N_max, Nt, Ns, P_sum in [(8, 48, 48, 60), (10, 64, 64, 100), (12, 80, 80, 140), (14, 96, 96, 180)]:
        sR = solve_floquet_state(f_it2T, R_R, w, g, E0, N_max, Nt=Nt, Ns=Ns, P_sum=P_sum)
        sS = solve_floquet_state(f_it2T, R_S_inv, w, g, E0, N_max, Nt=Nt, Ns=Ns, P_sum=P_sum)
        rel_G = abs(sR["Gamma_G0"] - sS["Gamma_G0"]) / sR["Gamma_G0"]
        row = dict(N_max=N_max, Nt=Nt, Ns=Ns, P_sum=P_sum, ER=sR["E"],
                   Gamma_R=sR["Gamma_G0"], Gamma_pole_R=sR["Gamma_pole"],
                   dE_RS=abs(sR["E"] - sS["E"]), rel_dGamma_RS=rel_G)
        conv_rows.append(row)
        print(f"  conv N_max={N_max:2d} Nt={Nt} Ns={Ns} P={P_sum}: E={sR['E']:.10f} G={sR['Gamma_G0']:.10e} |dE|={row['dE_RS']:.2e} rel|dG|={rel_G:.2e}")

    # Production run at N_max=12, Nt=80, Ns=80, P_sum=140, fib_sphere=1200
    N_max = 12
    sR = solve_floquet_state(f_it2T, R_R, w, g, E0, N_max, Nt=80, Ns=80, P_sum=140)
    sS = solve_floquet_state(f_it2T, R_S_inv, w, g, E0, N_max, Nt=80, Ns=80, P_sum=140)
    pts, wt = fib_sphere(1200)
    peaks = []
    sum_R = sum_S = 0.0
    cR_dir = np.zeros_like(sR["c"]); cR_dir.reshape(len(g), -1)[:, N_max] = c0_R
    cS_dir = np.zeros_like(sS["c"]); cS_dir.reshape(len(g), -1)[:, N_max] = c0_R
    for n in range(1, 22):
        En = sR["E"] + n * omega - f_it2T.Up
        if En <= 0:
            continue
        kn = np.sqrt(2.0 * En)
        k_vecs = kn * pts
        n_arr = np.full(len(pts), n, dtype=int)
        TR = compute_T(f_it2T, R_R, w, g, sR["c"], N_max, k_vecs, n_arr, Nt=128)
        TS = compute_T(f_it2T, R_S_inv, w, g, sS["c"], N_max, k_vecs, n_arr, Nt=128)
        PR, PS = np.abs(TR) ** 2, np.abs(TS) ** 2
        YR = float((kn / (4.0 * np.pi ** 2)) * wt * np.sum(PR))
        YS = float((kn / (4.0 * np.pi ** 2)) * wt * np.sum(PS))
        sum_R += YR; sum_S += YS
        TRd = compute_T(f_it2T, R_R, w, g, cR_dir, N_max, k_vecs, n_arr, Nt=128)
        TSd = compute_T(f_it2T, R_S_inv, w, g, cS_dir, N_max, k_vecs, n_arr, Nt=128)
        PRd, PSd = np.abs(TRd) ** 2, np.abs(TSd) ** 2
        max_pecd = float(np.max(np.abs(2.0 * (PR - PS) / (PR + PS + 1e-30))))
        max_pecd_d = float(np.max(np.abs(2.0 * (PRd - PSd) / (PRd + PSd + 1e-30))))
        icd_n = float(2.0 * (YR - YS) / (YR + YS + 1e-30))
        peaks.append(dict(n=n, En=float(En), YR=YR, YS=YS, ICD_n=icd_n, max_PECD=max_pecd, max_PECD_dir=max_pecd_d))
        if n <= 15:
            print(f"  i*tau2*T n={n:2d}: YR={YR:.4e} YS={YS:.4e} ICD_n={icd_n:+.4e} max|PECD|={max_pecd:.3f} max|PECD_dir|={max_pecd_d:.2e}")

    tot_icd_sym = float(2.0 * (sum_R - sum_S) / (sum_R + sum_S))
    opt_ratio_R = float(sum_R / sR["Gamma_G0"])
    opt_ratio_S = float(sum_S / sS["Gamma_G0"])
    print(f"  i*tau2*T optical theorem: sumR/G0={opt_ratio_R:.8f}, sumS/G0={opt_ratio_S:.8f}, TOTAL ICD={tot_icd_sym:+.3e}")

    # Broken phase
    sRb = solve_floquet_state(f_it2T_brk, R_R, w, g, E0, N_max, Nt=80, Ns=80, P_sum=140)
    sSb = solve_floquet_state(f_it2T_brk, R_S_inv, w, g, E0, N_max, Nt=80, Ns=80, P_sum=140)
    tot_icd_brk = float(2.0 * (sRb["Gamma_G0"] - sSb["Gamma_G0"]) / (sRb["Gamma_G0"] + sSb["Gamma_G0"]))
    print(f"  i*tau2*T BROKEN (cos 2wt): Gamma_R={sRb['Gamma_G0']:.8e}, Gamma_S={sSb['Gamma_G0']:.8e}, TOTAL ICD={tot_icd_brk:+.4e}")

    # Verify sphere quadrature convergence for optical theorem + TOTAL ICD
    sphere_conv = []
    for Ns_pts in [400, 1200, 2400]:
        p_s, w_s = fib_sphere(Ns_pts)
        s1 = s2 = 0.0
        for n in range(8, 22):
            En = sR["E"] + n * omega - f_it2T.Up
            if En <= 0:
                continue
            kn = np.sqrt(2.0 * En)
            n_arr = np.full(len(p_s), n, dtype=int)
            PR = np.abs(compute_T(f_it2T, R_R, w, g, sR["c"], N_max, kn * p_s, n_arr, Nt=128)) ** 2
            PS = np.abs(compute_T(f_it2T, R_S_inv, w, g, sS["c"], N_max, kn * p_s, n_arr, Nt=128)) ** 2
            s1 += float((kn / (4.0 * np.pi ** 2)) * w_s * np.sum(PR))
            s2 += float((kn / (4.0 * np.pi ** 2)) * w_s * np.sum(PS))
        sphere_conv.append(dict(N_sphere=Ns_pts, ratio_R=s1 / sR["Gamma_G0"], total_ICD=2.0 * (s1 - s2) / (s1 + s2)))
        print(f"  sphere_conv N={Ns_pts:4d}: ratio_R={s1/sR['Gamma_G0']:.8f}, total_ICD={2*(s1-s2)/(s1+s2):+.3e}")

    # 2. Check unitary improper fields from Neufeld 2025 (2505.16273) on FIXED partner pair AND SO(3) ensemble!
    # 2a. Non-collinear co-rotating omega + 3*omega: i*tau2 symmetry ONLY!
    theta_op = np.deg2rad(10.0)
    k1 = np.array([np.sin(theta_op / 2), 0.0, np.cos(theta_op / 2)])
    k2 = np.array([-np.sin(theta_op / 2), 0.0, np.cos(theta_op / 2)])
    e1x = np.array([np.cos(theta_op / 2), 0.0, -np.sin(theta_op / 2)])
    e1y = np.array([0.0, 1.0, 0.0])
    e2x = np.array([np.cos(theta_op / 2), 0.0, np.sin(theta_op / 2)])
    e2y = np.array([0.0, 1.0, 0.0])
    f_it2 = PeriodicField(omega, {
        1: 0.05 * (e1x + 1j * e1y),
        3: 0.08 * (e2x + 1j * e2y),
    })
    assert f_it2.sym_error(-np.eye(3), f_it2.T / 2.0) < 1e-14
    sR_it2 = solve_floquet_state(f_it2, R_R, w, g, E0, 10, Nt=64, Ns=64, P_sum=100)
    sS_it2 = solve_floquet_state(f_it2, R_S_inv, w, g, E0, 10, Nt=64, Ns=64, P_sum=100)
    n_test = 10
    kn = np.sqrt(2.0 * (sR_it2["E"] + n_test * omega - f_it2.Up))
    PR_it2 = np.abs(compute_T(f_it2, R_R, w, g, sR_it2["c"], 10, kn * pts, np.full(len(pts), n_test))) ** 2
    PS_it2 = np.abs(compute_T(f_it2, R_S_inv, w, g, sS_it2["c"], 10, -kn * pts, np.full(len(pts), n_test))) ** 2
    PS_it2_same = np.abs(compute_T(f_it2, R_S_inv, w, g, sS_it2["c"], 10, kn * pts, np.full(len(pts), n_test))) ** 2
    err_it2 = rel_diff_P(PR_it2, PS_it2)
    sig_it2 = rel_diff_P(PR_it2, PS_it2_same)
    print(f"  Unitary i*tau2 (non-coll w+3w, n={n_test}): P_R(-k) vs P_S(k) = {err_it2:.2e}, P_R(k) vs P_S(k) = {sig_it2:.3f}, ICD_tot={2*(sR_it2['Gamma_G0']-sS_it2['Gamma_G0'])/(sR_it2['Gamma_G0']+sS_it2['Gamma_G0']):+.2e}")

    # 2b. Crossed-beam omega + 2*omega + 3*omega: s4*tau4 symmetry!
    # Check: E1(t) = w co-circ xy, E3(t) = 3w counter-circ xy, E2(t) = 2w lin z
    # Under s4 = sigma_xy @ Rz(pi/2): (x,y,z)->(-y,x,-z)
    # e^{-iwt}(x+iy): Rz(pi/2)(x+iy) = (y-ix) = -i(x+iy), tau4: e^{-i pi/2}=-i => product (-i)(-i)=-1?
    # Use Rz(-pi/2)(x+iy) = +i(x+iy), tau4: e^{-i pi/2}=-i => +1!
    # 3w counter-circ e^{-3iwt}(x-iy): Rz(-pi/2)(x-iy) = -i(x-iy), tau4: e^{-3i pi/2}=+i => +1!
    # 2w lin z: sigma_xy(z)=-z, tau4: cos(2w(t+T/4))=cos(2wt+pi)=-cos(2wt) => +1!
    S4 = np.diag([1.0, 1.0, -1.0]) @ rot_z(-np.pi / 2.0)
    f_s4 = PeriodicField(omega, {
        1: np.array([0.038, 0.038j, 0.0]),
        2: np.array([0.0, 0.0, 0.045]),
        3: np.array([0.042, -0.042j, 0.0]),
    })
    assert f_s4.sym_error(S4, f_s4.T / 4.0) < 1e-14
    R_S_s4 = R_R @ S4.T
    sR_s4 = solve_floquet_state(f_s4, R_R, w, g, E0, 10, Nt=64, Ns=64, P_sum=100)
    sS_s4 = solve_floquet_state(f_s4, R_S_s4, w, g, E0, 10, Nt=64, Ns=64, P_sum=100)
    kn_s4 = np.sqrt(2.0 * (sR_s4["E"] + n_test * omega - f_s4.Up))
    PR_s4 = np.abs(compute_T(f_s4, R_R, w, g, sR_s4["c"], 10, kn_s4 * pts, np.full(len(pts), n_test))) ** 2
    PS_s4 = np.abs(compute_T(f_s4, R_S_s4, w, g, sS_s4["c"], 10, (kn_s4 * pts) @ S4.T, np.full(len(pts), n_test))) ** 2
    PS_s4_same = np.abs(compute_T(f_s4, R_S_s4, w, g, sS_s4["c"], 10, kn_s4 * pts, np.full(len(pts), n_test))) ** 2
    err_s4 = rel_diff_P(PR_s4, PS_s4)
    sig_s4 = rel_diff_P(PR_s4, PS_s4_same)
    print(f"  Unitary s4*tau4 (w+2w+3w, n={n_test}): P_R(S4 k) vs P_S(k) = {err_s4:.2e}, P_R(k) vs P_S(k) = {sig_s4:.3f}")

    # 2c. SO(3) orientation-averaged chiral ensemble test for i*tau2, s4*tau4, and antiunitary i*tau2*T!
    ens_res = []
    ens_res.append(check_ensemble_pair(R_R, w, g, E0, c0_R, "unitary i*tau2", f_it2, -np.eye(3)))
    ens_res.append(check_ensemble_pair(R_R, w, g, E0, c0_R, "unitary s4*tau4", f_s4, S4))
    ens_res.append(check_ensemble_pair(R_R, w, g, E0, c0_R, "antiunitary i*tau2*T", f_it2T, -np.eye(3), +np.eye(3)))
    # Antiunitary locally chiral non-collinear omega+2*omega (sigma_xz*T at dphi=0 vs broken dphi=pi/2)
    alpha_tilt = np.deg2rad(35.0)
    f_loc_sym = PeriodicField(omega, {
        1: np.array([0.05 * np.cos(alpha_tilt), 0.03j, 0.05 * np.sin(alpha_tilt)]),
        2: np.array([0.0, 0.0, 0.045]),
    })
    f_loc_brk = PeriodicField(omega, {
        1: np.array([0.05 * np.cos(alpha_tilt), 0.03j, 0.05 * np.sin(alpha_tilt)]),
        2: np.array([0.0, 0.0, 0.045j]),
    })
    sig_xz = np.diag([1.0, -1.0, 1.0])
    assert f_loc_sym.sym_error(sig_xz, 0.0, antiunitary=True) < 1e-14
    assert f_loc_brk.sym_error(sig_xz, 0.0, antiunitary=True) > 1e-2
    R_S_xz, _, _ = chiral_mol(-1.0, "sigma_xz")
    sR_ls = solve_floquet_state(f_loc_sym, R_R, w, g, E0, 10, Nt=64, Ns=64, P_sum=100)
    sS_ls = solve_floquet_state(f_loc_sym, R_S_xz, w, g, E0, 10, Nt=64, Ns=64, P_sum=100)
    sR_lb = solve_floquet_state(f_loc_brk, R_R, w, g, E0, 10, Nt=64, Ns=64, P_sum=100)
    sS_lb = solve_floquet_state(f_loc_brk, R_S_xz, w, g, E0, 10, Nt=64, Ns=64, P_sum=100)
    kn_ls = np.sqrt(2.0 * (sR_ls["E"] + 10 * omega - f_loc_sym.Up))
    PR_ls = np.abs(compute_T(f_loc_sym, R_R, w, g, sR_ls["c"], 10, kn_ls * pts, np.full(len(pts), 10))) ** 2
    # -sigma_xz * k = (-kx, +ky, -kz)
    PS_ls = np.abs(compute_T(f_loc_sym, R_S_xz, w, g, sS_ls["c"], 10, (kn_ls * pts) @ (-sig_xz).T, np.full(len(pts), 10))) ** 2
    cR_ld = np.zeros_like(sR_ls["c"]); cR_ld.reshape(len(g), -1)[:, 10] = c0_R
    cS_ld = np.zeros_like(sS_ls["c"]); cS_ld.reshape(len(g), -1)[:, 10] = c0_R
    PR_lsd = np.abs(compute_T(f_loc_sym, R_R, w, g, cR_ld, 10, kn_ls * pts, np.full(len(pts), 10))) ** 2
    PS_lsd = np.abs(compute_T(f_loc_sym, R_S_xz, w, g, cS_ld, 10, (kn_ls * pts) @ (-sig_xz).T, np.full(len(pts), 10))) ** 2
    loc_icd_sym = float(2.0 * (sR_ls["Gamma_G0"] - sS_ls["Gamma_G0"]) / (sR_ls["Gamma_G0"] + sS_ls["Gamma_G0"]))
    loc_icd_brk = float(2.0 * (sR_lb["Gamma_G0"] - sS_lb["Gamma_G0"]) / (sR_lb["Gamma_G0"] + sS_lb["Gamma_G0"]))
    print(f"  Locally chiral w+2w (sigma_xz*T, dphi=0): P_R(k) vs P_S(-sig_xz k) = {rel_diff_P(PR_ls, PS_ls):.3f}, dir = {rel_diff_P(PR_lsd, PS_lsd):.2e}, ICD_tot={loc_icd_sym:+.2e}")
    print(f"  Locally chiral w+2w (broken, dphi=pi/2):  ICD_tot={loc_icd_brk:+.4e}")

    out["1A_chiral"] = {
        "field_i_tau2_T": {
            "omega": omega,
            "E0": float(E0),
            "Up": float(f_it2T.Up),
            "ER": float(sR["E"]),
            "ES": float(sS["E"]),
            "Gamma_R": sR["Gamma_G0"],
            "Gamma_S": sS["Gamma_G0"],
            "Gamma_pole_R": sR["Gamma_pole"],
            "optical_ratio_R": opt_ratio_R,
            "optical_ratio_S": opt_ratio_S,
            "total_ICD_sym": tot_icd_sym,
            "total_ICD_broken": tot_icd_brk,
            "peaks": peaks,
            "convergence": conv_rows,
            "sphere_convergence": sphere_conv,
        },
        "unitary_i_tau2": {"rel_P_sym": err_it2, "rel_P_raw_chiral": sig_it2, "total_ICD": float(2 * (sR_it2["Gamma_G0"] - sS_it2["Gamma_G0"]) / (sR_it2["Gamma_G0"] + sS_it2["Gamma_G0"]))},
        "unitary_s4_tau4": {"rel_P_sym": err_s4, "rel_P_raw_chiral": sig_s4},
        "locally_chiral_sigma_xz_T": {
            "rel_P_exact": rel_diff_P(PR_ls, PS_ls),
            "rel_P_dir": rel_diff_P(PR_lsd, PS_lsd),
            "total_ICD_sym": loc_icd_sym,
            "total_ICD_broken": loc_icd_brk,
        },
        "so3_ensemble": ens_res,
    }


def run_1B_stabilizer_and_orders(out):
    print("\n=== (1B) Stabilizer / ATI photon-order rules & counterexamples ===")
    omega = 0.14
    # Single-center s-wave atom (exact O(3) target!)
    R_atom = np.array([[0.0, 0.0, 0.0]])
    w_atom = np.array([0.8])
    g_atom = np.array([2.2])
    E0_a, _ = field_free_bound_state(R_atom, w_atom, g_atom)
    print(f"  Single-center s-atom E0 = {E0_a:.8f}")
    pts, wt = fib_sphere(600)

    # 1. Linear omega along z: odd-n vanish on k_z = 0 (sigma_xy * tau2)!
    f_lin = PeriodicField(omega, {1: np.array([0.0, 0.0, 0.075])})
    s_lin = solve_floquet_state(f_lin, R_atom, w_atom, g_atom, E0_a, 14, Nt=64, Ns=64, P_sum=100)
    lin_rows = []
    for n in range(6, 13):
        En = s_lin["E"] + n * omega - f_lin.Up
        if En <= 0:
            continue
        kn = np.sqrt(2.0 * En)
        keq = kn * np.array([[1.0, 0.0, 0.0], [0.6, 0.8, 0.0]])
        koff = kn * np.array([[0.6, 0.0, 0.8]])
        Peq = float(np.max(np.abs(compute_T(f_lin, R_atom, w_atom, g_atom, s_lin["c"], 14, keq, np.array([n, n]))) ** 2))
        Poff = float(np.abs(compute_T(f_lin, R_atom, w_atom, g_atom, s_lin["c"], 14, koff, np.array([n])))[0] ** 2)
        lin_rows.append(dict(n=n, Peq=Peq, Poff=Poff))
        print(f"  Linear w (s-atom) n={n:2d}: P(k_z=0)={Peq:.2e}, P(off-eq)={Poff:.2e}")

    # 2. Orthogonal omega+2*omega (sigma_yz * tau2): odd-n vanish on k_x = 0!
    f_ort = PeriodicField(omega, {1: np.array([0.065, 0.0, 0.0]), 2: np.array([0.0, 0.055j, 0.0])})
    s_ort = solve_floquet_state(f_ort, R_atom, w_atom, g_atom, E0_a, 14, Nt=64, Ns=64, P_sum=100)
    ort_rows = []
    for n in range(6, 13):
        En = s_ort["E"] + n * omega - f_ort.Up
        if En <= 0:
            continue
        kn = np.sqrt(2.0 * En)
        k_yz = kn * np.array([[0.0, 0.6, 0.8], [0.0, 1.0, 0.0]])
        k_off = kn * np.array([[0.6, 0.8, 0.0]])
        Pyz = float(np.max(np.abs(compute_T(f_ort, R_atom, w_atom, g_atom, s_ort["c"], 14, k_yz, np.array([n, n]))) ** 2))
        Poff = float(np.abs(compute_T(f_ort, R_atom, w_atom, g_atom, s_ort["c"], 14, k_off, np.array([n])))[0] ** 2)
        # Check P(-kx, ky, kz) == P(kx, ky, kz)
        P1 = np.abs(compute_T(f_ort, R_atom, w_atom, g_atom, s_ort["c"], 14, kn * pts, np.full(len(pts), n))) ** 2
        P2 = np.abs(compute_T(f_ort, R_atom, w_atom, g_atom, s_ort["c"], 14, (kn * pts) * np.array([-1, 1, 1]), np.full(len(pts), n))) ** 2
        ort_rows.append(dict(n=n, P_kx0=Pyz, P_off=Poff, sym_err=rel_diff_P(P1, P2)))
        print(f"  Orthog w+2w (s-atom) n={n:2d}: P(k_x=0)={Pyz:.2e}, P(off)={Poff:.2e}, sym_err={ort_rows[-1]['sym_err']:.2e}")

    # 3. Counter-rotating bicircular (1,2) and (2,3) and co-rotating (1,3)
    bicirc_results = {}
    for name, coeffs, N_fold, r_val in [
        ("counter_1_2", {1: np.array([0.055, 0.055j, 0.0]), 2: np.array([0.055, -0.055j, 0.0])}, 3, 1),
        ("counter_2_3", {2: np.array([0.06, 0.06j, 0.0]), 3: np.array([0.06, -0.06j, 0.0])}, 5, 2),
        ("corot_1_3",   {1: np.array([0.05, 0.05j, 0.0]), 3: np.array([0.06, 0.06j, 0.0])}, 2, 1),
    ]:
        f_bc = PeriodicField(omega, coeffs)
        s_bc = solve_floquet_state(f_bc, R_atom, w_atom, g_atom, E0_a, 14, Nt=64, Ns=64, P_sum=100)
        rows = []
        max_rot_err = 0.0
        for n in range(6, 15):
            En = s_bc["E"] + n * omega - f_bc.Up
            if En <= 0:
                continue
            kn = np.sqrt(2.0 * En)
            Pz = float(np.abs(compute_T(f_bc, R_atom, w_atom, g_atom, s_bc["c"], 14, np.array([[0.0, 0.0, kn]]), np.array([n])))[0] ** 2)
            Pall = np.abs(compute_T(f_bc, R_atom, w_atom, g_atom, s_bc["c"], 14, kn * pts, np.full(len(pts), n))) ** 2
            Prot = np.abs(compute_T(f_bc, R_atom, w_atom, g_atom, s_bc["c"], 14, (kn * pts) @ rot_z(2 * np.pi / N_fold).T, np.full(len(pts), n))) ** 2
            Yn = float((kn / (4.0 * np.pi ** 2)) * wt * np.sum(Pall))
            max_rot_err = max(max_rot_err, rel_diff_P(Pall, Prot))
            rows.append(dict(n=n, allowed_on_axis=(n % N_fold == 0), P_zaxis=Pz, Y_n=Yn))
        bicirc_results[name] = dict(N_fold=N_fold, max_rot_err=max_rot_err, rows=rows)
        print(f"  Bicircular {name} (N={N_fold}): max_rot_err={max_rot_err:.2e}")
        for r in rows[:6]:
            print(f"    n={r['n']:2d} (allowed={str(r['allowed_on_axis']):5s}): P(0,0,k)={r['P_zaxis']:.2e}, Y_n={r['Y_n']:.2e}")

    # 4. Counterexample: tilted homonuclear dimer in counter-rotating (1,2) fills ALL n on z-axis!
    f_12 = PeriodicField(omega, {1: np.array([0.045, 0.045j, 0.0]), 2: np.array([0.045, -0.045j, 0.0])})
    d_tilt = np.array([0.6, 0.3, 0.5])
    R_dim = np.stack([+d_tilt, -d_tilt])
    w_dim = np.array([0.75, 0.75])
    g_dim = np.array([1.45, 1.45])
    E0_d, c0_d = field_free_bound_state(R_dim, w_dim, g_dim)
    s_dim = solve_floquet_state(f_12, R_dim, w_dim, g_dim, E0_d, 14, Nt=64, Ns=64, P_sum=100, c0_ref=c0_d)
    assert s_dim["res"] < 1e-4, f"dimer did not converge: res={s_dim['res']}"
    dim_rows = []
    for n in range(7, 15):
        En = s_dim["E"] + n * omega - f_12.Up
        if En <= 0:
            continue
        kn = np.sqrt(2.0 * En)
        Pz = float(np.abs(compute_T(f_12, R_dim, w_dim, g_dim, s_dim["c"], 14, np.array([[0.0, 0.0, kn]]), np.array([n])))[0] ** 2)
        dim_rows.append(dict(n=n, P_zaxis=Pz))
    print(f"  Tilted dimer (E0={E0_d:.3f}, res={s_dim['res']:.1e}) in bicircular (1,2) [counterexample]:",
          ", ".join(f"n={r['n']}:{r['P_zaxis']:.2e}" for r in dim_rows))

    # 5. Crossed-beam s4*tau4 on s-atom: 2*omega spacing on z-axis, 4*omega at k=0 threshold!
    f_s4 = PeriodicField(omega, {1: np.array([0.045, 0.045j, 0.0]), 2: np.array([0.0, 0.0, 0.055]), 3: np.array([0.05, -0.05j, 0.0])})
    s_s4a = solve_floquet_state(f_s4, R_atom, w_atom, g_atom, E0_a, 14, Nt=64, Ns=64, P_sum=100)
    s4_rows = []
    for n in range(6, 13):
        En = s_s4a["E"] + n * omega - f_s4.Up
        if En <= 0:
            continue
        kn = np.sqrt(2.0 * En)
        Pz = float(np.abs(compute_T(f_s4, R_atom, w_atom, g_atom, s_s4a["c"], 14, np.array([[0.0, 0.0, kn]]), np.array([n])))[0] ** 2)
        # Also evaluate T^{(n)}(k=0) directly (threshold amplitude!)
        P0 = float(np.abs(compute_T(f_s4, R_atom, w_atom, g_atom, s_s4a["c"], 14, np.array([[0.0, 0.0, 0.0]]), np.array([n])))[0] ** 2)
        s4_rows.append(dict(n=n, P_zaxis=Pz, P_k0_amp2=P0))
        print(f"  s4*tau4 (s-atom) n={n:2d}: P(0,0,k)={Pz:.2e} (2w rule), |T(k=0)|^2={P0:.2e} (4w rule)")

    # 6. Negative test: Elliptical DS e_3 * tau3 is NOT a symmetry of isotropic ATI!
    # E(t) = b_eps @ E_bicirc(t), eps = 0.5 along x
    eps = 0.5
    b_eps = np.diag([eps, 1.0, 1.0])
    e3 = b_eps @ rot_z(-2.0 * np.pi / 3.0) @ np.diag([1.0 / eps, 1.0, 1.0])
    f_ell = PeriodicField(omega, {
        1: b_eps @ np.array([0.055, 0.055j, 0.0]),
        2: b_eps @ np.array([0.055, -0.055j, 0.0]),
    })
    assert f_ell.sym_error(e3, f_ell.T / 3.0) < 1e-14
    s_ell = solve_floquet_state(f_ell, R_atom, w_atom, g_atom, E0_a, 14, Nt=64, Ns=64, P_sum=100)
    n_e = 11
    kn_e = np.sqrt(2.0 * (s_ell["E"] + n_e * omega - f_ell.Up))
    phi = np.linspace(0, 2 * np.pi, 60, endpoint=False)
    k_xy = kn_e * np.stack([np.cos(phi), np.sin(phi), np.zeros_like(phi)], axis=1)
    k_e3 = k_xy @ e3.T  # naive elliptical image
    P_xy = np.abs(compute_T(f_ell, R_atom, w_atom, g_atom, s_ell["c"], 14, k_xy, np.full(len(phi), n_e))) ** 2
    P_r3 = np.abs(compute_T(f_ell, R_atom, w_atom, g_atom, s_ell["c"], 14, k_xy @ rot_z(2 * np.pi / 3).T, np.full(len(phi), n_e))) ** 2
    P_e3 = np.abs(compute_T(f_ell, R_atom, w_atom, g_atom, s_ell["c"], 14, k_e3, np.full(len(phi), n_e))) ** 2
    # Check exact unitary r_2*tau2? No, (1,2) has no r2. Only sigma_xy!
    err_r3_ell = rel_diff_P(P_xy, P_r3)
    err_e3_ell = rel_diff_P(P_xy, P_e3)
    print(f"  NEGATIVE TEST e3*tau3 (b_eps=0.5): field sym err={f_ell.sym_error(e3, f_ell.T/3):.1e}, P(r3 k) vs P(k)={err_r3_ell:.3f}, P(e3 k) vs P(k)={err_e3_ell:.3f}")

    # Also verify exact r_n*tau_n holds on s-atom in s4*tau4 off-axis!
    S4 = np.diag([1.0, 1.0, -1.0]) @ rot_z(-np.pi / 2.0)
    n_s = 10
    kn_s = np.sqrt(2.0 * (s_s4a["E"] + n_s * omega - f_s4.Up))
    Ps1 = np.abs(compute_T(f_s4, R_atom, w_atom, g_atom, s_s4a["c"], 14, kn_s * pts, np.full(len(pts), n_s))) ** 2
    Ps2 = np.abs(compute_T(f_s4, R_atom, w_atom, g_atom, s_s4a["c"], 14, (kn_s * pts) @ S4.T, np.full(len(pts), n_s))) ** 2
    print(f"  s4*tau4 (s-atom) 3D P(S4 k) vs P(k) = {rel_diff_P(Ps1, Ps2):.2e}")

    out["1B_stabilizer"] = {
        "E0_atom": float(E0_a),
        "linear_z_s_atom": lin_rows,
        "orthogonal_w2w_s_atom": ort_rows,
        "bicircular": bicirc_results,
        "tilted_dimer_counterexample": dim_rows,
        "s4_tau4_s_atom": s4_rows,
        "s4_tau4_3d_err": rel_diff_P(Ps1, Ps2),
        "negative_elliptical_e3": {"err_r3": err_r3_ell, "err_e3": err_e3_ell, "field_sym_err": f_ell.sym_error(e3, f_ell.T / 3.0)},
    }


def run_1C_synthetic_ds(out):
    print("\n=== (1C) Synthetic DS ('selection rules for breaking selection rules') ===")
    omega = 0.14
    R_atom = np.array([[0.0, 0.0, 0.0]])
    w_atom = np.array([0.8])
    g_atom = np.array([2.2])
    E0_a, _ = field_free_bound_state(R_atom, w_atom, g_atom)

    # Test 1: Linear w (z) + weak parallel 2w (z) vs perpendicular 2w (x) on k_z=0, odd n=11 (above threshold)!
    lams = [1e-4, 3e-4, 1e-3]
    par_y, perp_y = [], []
    for lam in lams:
        fp = PeriodicField(omega, {1: np.array([0.0, 0.0, 0.075]), 2: np.array([0.0, 0.0, lam])})
        sp = solve_floquet_state(fp, R_atom, w_atom, g_atom, E0_a, 14, Nt=64, Ns=64, P_sum=100)
        kn = np.sqrt(2.0 * (sp["E"] + 11 * omega - fp.Up))
        P11 = float(np.abs(compute_T(fp, R_atom, w_atom, g_atom, sp["c"], 14, np.array([[kn, 0.0, 0.0]]), np.array([11])))[0] ** 2)
        par_y.append(P11)

        fx = PeriodicField(omega, {1: np.array([0.0, 0.0, 0.075]), 2: np.array([lam, 0.0, 0.0])})
        sx = solve_floquet_state(fx, R_atom, w_atom, g_atom, E0_a, 14, Nt=64, Ns=64, P_sum=100)
        knx = np.sqrt(2.0 * (sx["E"] + 11 * omega - fx.Up))
        P11x = float(np.abs(compute_T(fx, R_atom, w_atom, g_atom, sx["c"], 14, np.array([[knx, 0.0, 0.0]]), np.array([11])))[0] ** 2)
        perp_y.append(P11x)

    slope_par = float(np.polyfit(np.log(lams), np.log(par_y), 1)[0])
    print(f"  Linear w + lam*2w on k_z=0 (n=11): parallel slope={slope_par:.4f} (pred 2.0), perp max={max(perp_y):.2e} (pred 0)")

    # Test 2: Counter-rotating (w, 3w) [N=4: allowed 4q] + weak co-rotating circular 2w [eta = i]!
    # Predict on z-axis: n=12 (4q) ~ lam^0, n=13 (4q+1) ~ lam^2, n=14 (4q+2) ~ lam^4, n=15 (4q+3) ~ lam^2!
    lams2 = [2e-4, 4e-4, 8e-4, 1.6e-3]
    data_4 = {12: [], 13: [], 14: [], 15: []}
    for lam in lams2:
        f4 = PeriodicField(omega, {
            1: np.array([0.05, 0.05j, 0.0]),
            2: np.array([lam, lam * 1j, 0.0]),
            3: np.array([0.05, -0.05j, 0.0]),
        })
        s4 = solve_floquet_state(f4, R_atom, w_atom, g_atom, E0_a, 16, Nt=80, Ns=64, P_sum=100)
        for n in [12, 13, 14, 15]:
            kn = np.sqrt(2.0 * (s4["E"] + n * omega - f4.Up))
            Pn = float(np.abs(compute_T(f4, R_atom, w_atom, g_atom, s4["c"], 16, np.array([[0.0, 0.0, kn]]), np.array([n])))[0] ** 2)
            data_4[n].append(Pn)
    slopes_4 = {n: float(np.polyfit(np.log(lams2), np.log(data_4[n]), 1)[0]) for n in [12, 13, 14, 15]}
    print("  Counter (w,3w) + lam*2w_circ on z-axis slopes:",
          ", ".join(f"n={n}:{slopes_4[n]:.4f}" for n in [12, 13, 14, 15]), "(pred 0, 2, 4, 2)")

    out["1C_synthetic_ds"] = {
        "linear_plus_2w": {"n": 11, "lams": lams, "parallel_n11_kz0": par_y, "parallel_slope": slope_par, "perp_n11_kz0": perp_y},
        "counter_w3w_plus_2w": {"lams": lams2, "yields": {str(k): v for k, v in data_4.items()}, "slopes": {str(k): v for k, v in slopes_4.items()}},
    }


def main():
    t0 = time.time()
    os.makedirs("submission/PC-005270/data", exist_ok=True)
    out = {}
    run_1A_chiral_and_antiunitary(out)
    run_1B_stabilizer_and_orders(out)
    run_1C_synthetic_ds(out)
    out["wall_time_s"] = round(time.time() - t0, 2)
    with open("submission/PC-005270/data/verify_1_floquet_ls_3d.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved submission/PC-005270/data/verify_1_floquet_ls_3d.json in {out['wall_time_s']}s")


if __name__ == "__main__":
    main()
