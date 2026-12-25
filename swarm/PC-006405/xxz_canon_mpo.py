#!/usr/bin/env python3
"""Mixed-canonical real-Pauli MPO evolution of S_0^z(t) in the integrable
Trotterized XXZ chain (no Vidal inversions; preserves norm and total Sz).

Verified against exact diagonalization (L=8) to machine precision (~2e-16).
"""
import argparse
import time
import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm

id2 = np.eye(2, dtype=np.complex128)
sx = np.array([[0, 1], [1, 0]], dtype=np.complex128)
sy = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
sz = np.array([[1, 0], [0, -1]], dtype=np.complex128)


class CanonMPO:
    def __init__(self, L, Delta, tau, chi_max=128, cutoff=1e-11, init_site=None):
        self.L = L
        self.chi_max = chi_max
        self.cutoff = cutoff
        h2 = 0.25 * (np.kron(sx, sx) + np.kron(sy, sy) + Delta * np.kron(sz, sz))
        U = expm(-1j * tau * h2)
        P1 = [id2 / np.sqrt(2), sx / np.sqrt(2), sy / np.sqrt(2), sz / np.sqrt(2)]
        P2 = [np.kron(P1[a], P1[b]) for a in range(4) for b in range(4)]
        G = np.zeros((16, 16), dtype=np.float64)
        for j in range(16):
            op = U @ P2[j] @ U.conj().T
            for i in range(16):
                G[i, j] = np.trace(P2[i] @ op).real
        assert np.max(np.abs(G.T @ G - np.eye(16))) < 1e-12
        self.G = G.reshape(4, 4, 4, 4)
        if init_site is None:
            init_site = L // 2
        self.M = [np.zeros((1, 4, 1), dtype=np.float64) for _ in range(L)]
        for j in range(L):
            self.M[j][0, 0, 0] = 1.0
        self.M[init_site][0, 3, 0] = 1.0
        self.M[init_site][0, 0, 0] = 0.0
        self.center = init_site
        self.left_act = init_site
        self.right_act = init_site
        self.max_disc = 0.0

    def move_center(self, target):
        while self.center < target:
            j = self.center
            dl, dp, dr = self.M[j].shape
            Q, R = np.linalg.qr(self.M[j].reshape(dl * dp, dr), mode="reduced")
            k = Q.shape[1]
            self.M[j] = Q.reshape(dl, dp, k)
            self.M[j + 1] = np.tensordot(R, self.M[j + 1], axes=(1, 0))
            self.center += 1
        while self.center > target:
            j = self.center
            dl, dp, dr = self.M[j].shape
            Q, R = np.linalg.qr(self.M[j].reshape(dl, dp * dr).T, mode="reduced")
            k = Q.shape[1]
            self.M[j] = Q.T.reshape(k, dp, dr)
            self.M[j - 1] = np.tensordot(self.M[j - 1], R.T, axes=(2, 0))
            self.center -= 1

    def apply_gate(self, j, dir_right=True):
        if self.center < j:
            self.move_center(j)
        elif self.center > j + 1:
            self.move_center(j + 1)
        th = np.tensordot(self.M[j], self.M[j + 1], axes=(2, 0))
        th = np.einsum("pqab,labr->lpqr", self.G, th)
        dl, _, _, dr = th.shape
        U, S, Vt = np.linalg.svd(th.reshape(dl * 4, 4 * dr), full_matrices=False)
        norm2 = float(np.sum(S ** 2))
        if self.cutoff > 0 and norm2 > 0:
            cs = np.cumsum(S[::-1] ** 2)[::-1]
            tail = np.append(cs, 0.0)
            k = int(np.searchsorted(-tail, -self.cutoff * norm2))
            k = max(1, min(self.chi_max, k, len(S)))
        else:
            k = min(self.chi_max, len(S))
        if k < len(S):
            disc = float(np.sum(S[k:] ** 2)) / max(norm2, 1e-30)
            if disc > self.max_disc:
                self.max_disc = disc
        S_new = S[:k]
        if dir_right:
            self.M[j] = U[:, :k].reshape(dl, 4, k)
            self.M[j + 1] = (S_new[:, None] * Vt[:k, :]).reshape(k, 4, dr)
            self.center = j + 1
        else:
            self.M[j] = (U[:, :k] * S_new[None, :]).reshape(dl, 4, k)
            self.M[j + 1] = Vt[:k, :].reshape(k, 4, dr)
            self.center = j

    def step(self):
        lo = max(0, (self.left_act - 1) // 2 * 2)
        hi = min(self.L - 2, self.right_act // 2 * 2)
        for j in range(lo, hi + 1, 2):
            self.apply_gate(j, dir_right=True)
        self.left_act = max(0, lo)
        self.right_act = min(self.L - 1, hi + 1)
        lo2 = max(1, (self.left_act - 1) // 2 * 2 + 1)
        hi2 = min(self.L - 2, ((self.right_act - 1) // 2) * 2 + 1)
        if self.right_act % 2 == 1 and self.right_act < self.L - 1:
            hi2 = max(hi2, self.right_act)
        hi2 = min(self.L - 2, hi2)
        if hi2 % 2 == 0:
            hi2 -= 1
        for j in range(hi2, lo2 - 1, -2):
            self.apply_gate(j, dir_right=False)
        self.left_act = max(0, min(self.left_act, lo2))
        self.right_act = min(self.L - 1, max(self.right_act, hi2 + 1))

    def measure_C(self):
        vL = [None] * (self.L + 1)
        vL[0] = np.array([1.0])
        for j in range(self.L):
            vL[j + 1] = vL[j] @ self.M[j][:, 0, :]
        vR = [None] * (self.L + 1)
        vR[self.L] = np.array([1.0])
        for j in range(self.L - 1, -1, -1):
            vR[j] = self.M[j][:, 0, :] @ vR[j + 1]
        return np.array([0.25 * (vL[j] @ self.M[j][:, 3, :] @ vR[j + 1]) for j in range(self.L)], dtype=np.float64)


def ed_verify():
    L, Delta, tau = 8, 2.0, 1.0
    dim = 1 << L
    h2 = 0.25 * (np.kron(sx, sx) + np.kron(sy, sy) + Delta * np.kron(sz, sz))
    U2 = expm(-1j * tau * h2)

    def layer(start):
        M = np.eye(1, dtype=np.complex128)
        j = 0
        while j < L:
            if j >= start and j + 1 < L and (j - start) % 2 == 0:
                M = np.kron(M, U2)
                j += 2
            else:
                M = np.kron(M, id2)
                j += 1
        return M

    U = layer(1) @ layer(0)

    def op_site(mat, site):
        M = np.eye(1, dtype=np.complex128)
        for j in range(L):
            M = np.kron(M, mat if j == site else id2)
        return M

    op = op_site(0.5 * sz, L // 2)
    sim = CanonMPO(L, Delta, tau, chi_max=256, cutoff=0.0, init_site=L // 2)
    for st in range(1, 5):
        op = U @ op @ U.conj().T
        sim.step()
        Cm = sim.measure_C()
        Ce = np.array([np.trace(op @ op_site(0.5 * sz, r)).real / dim for r in range(L)])
        err = np.max(np.abs(Cm - Ce))
        print(f"ED step {st}: max err = {err:.2e}, norm={np.sum(Cm):.12f}")
        assert err < 1e-13


def exact_floquet_D(Delta, tau):
    eta = np.arccosh(np.sin(Delta * tau / 2.0) / np.sin(tau / 2.0))
    delta = np.arcsin(np.tan(tau / 2.0) * np.sinh(eta))

    def K_n(n, u):
        return (1.0 / np.pi) * np.sinh(n * eta) / (np.cosh(n * eta) - np.cos(2.0 * u))

    def rho0(n, u):
        return 0.5 * (n + 1) * (K_n(n, u) / n - K_n(n + 2, u) / (n + 2))

    sig2 = 0.0
    for n in range(1, 80):
        val, _ = quad(lambda u: abs(rho0(n, u + delta / 2) - rho0(n, u - delta / 2)), -np.pi / 2, np.pi / 2, limit=200)
        term = (n * (n + 2) / 36.0) * val
        sig2 += term
        if term < 1e-12:
            break
    # Exact Floquet diffusion constant: D_t = 8.0 * sig2 / tau (matches 1812.02701 Eq. 15 and 2602.24242 Fig. S1).
    return 8.0 * sig2 / tau


def run_case(Delta, tau, n_steps, chi, L=None):
    if L is None:
        L = max(44, 2 * n_steps + 16)
    D_exact = exact_floquet_D(Delta, tau)
    c0_exact = np.sqrt(D_exact / (4.0 * np.pi))
    print(f"\n=== Delta={Delta}, tau={tau}, chi={chi}, L={L} | D_exact={D_exact:.6f}, c0={c0_exact:.6f} ===", flush=True)
    t0 = time.time()
    se = CanonMPO(L, Delta, tau, chi_max=chi, cutoff=1e-11, init_site=L // 2)
    so = CanonMPO(L, Delta, tau, chi_max=chi, cutoff=1e-11, init_site=L // 2 + 1)
    re = np.arange(L) - L // 2
    ro = np.arange(L) - (L // 2 + 1)
    for st in range(1, n_steps + 1):
        se.step()
        so.step()
        if st in (1, 2, 4, 6, 8, 10, 12, 16, 20, 24):
            Ce, Co = se.measure_C(), so.measure_C()
            norm = 0.5 * (np.sum(Ce) + np.sum(Co))
            r2 = 0.5 * (np.sum(re ** 2 * Ce) + np.sum(ro ** 2 * Co))
            t = st * tau
            D_eff = 2.0 * r2 / t
            vQ = 0.5 * (np.sum(np.abs(re) * Ce) + np.sum(np.abs(ro) * Co))
            vQ_g = np.sqrt(D_eff * t / (4.0 * np.pi))
            print(
                f"st={st:2d} t={t:4.1f} norm={norm:.6f} disc={max(se.max_disc, so.max_disc):.1e} "
                f"D_eff={D_eff:.5f} VarQ={vQ:.6f} vQ-c0rt={vQ-c0_exact*np.sqrt(t):+.6f} vQ-vQG={vQ-vQ_g:+.6f}",
                flush=True,
            )
    print(f"Elapsed: {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--verify-ed", action="store_true")
    ap.add_argument("--delta", type=float, default=None)
    ap.add_argument("--tau", type=float, default=1.0)
    ap.add_argument("--steps", type=int, default=12)
    ap.add_argument("--chi", type=int, default=128)
    ap.add_argument("--L", type=int, default=None)
    args = ap.parse_args()
    if args.verify_ed or args.delta is None:
        ed_verify()
    if args.delta is not None:
        run_case(args.delta, args.tau, args.steps, args.chi, L=args.L)
