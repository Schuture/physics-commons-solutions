"""
Exact Choi-purity computation of Z(dt, y) and recursion-inverted W(dt, y) for:
  1. Space-time translation-invariant Trotterized mixed-field Ising chain
     H = sum_j (Z_j Z_{j+1} + 0.9 Z_j + 1.1 X_j) at delta_t = 0.2, 0.4, 0.8, 1.2, 1.6
     vs non-conserving Kicked_Ising_1.0 and SelfDual_KI_h=0.9 controls (dt = 1..6;
     pass --dt7 for dt = 7 on delta_t=0.4, 0.8 and SelfDual_KI_h=0.9).
  2. Commutator check ||[U_step, H]||_F / ||H||_F on periodic L=4 chain confirming
     O(delta_t^2) approximate energy conservation vs O(1) for kicked Ising.
  3. Individual random-circuit realizations comparing unconstrained Haar vs U(1) Haar
     at q=2 (dt = 2..5, n_samp = 160).

Runtime: ~40s without --dt7 (~15m with --dt7 on 1 CPU core).
Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
      python3 submission/PC-007580/ising_wz_exact.py [--dt7]
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import sys
import time
import numpy as np
from scipy.linalg import expm

X = np.array([[0, 1], [1, 0]], dtype=np.complex128)
Z_p = np.array([[1, 0], [0, -1]], dtype=np.complex128)
I2 = np.eye(2, dtype=np.complex128)


def apply_2q(psi, u, q1, n_qubits):
    dL = 1 << q1
    dR = 1 << (n_qubits - q1 - 2)
    dC = 1 << n_qubits
    t = psi.reshape(dL, 4, dR * dC)
    return np.einsum('ij,ljk->lik', u, t, optimize=True).reshape(dC, dC)


def compute_Z_grid(gates_grid, t1, x1, t2, q=2, use_lr_sym=False):
    dt = t2 - t1
    if dt == 1:
        K = q / (q * q + 1.0)
        return np.array([K, K])
    n = 2 * (dt - 1)
    dim = 1 << n
    x_start = x1 - dt + 1
    V = np.eye(dim, dtype=np.complex128)
    for tau in range(t2 - 1, t1, -1):
        p0 = x_start + (t2 - 1 - tau)
        for g in range(tau - t1):
            p = p0 + 2 * g
            V = apply_2q(V, gates_grid[(tau, p)], p - x_start, n)
    Vt = V.reshape([2] * (2 * n))
    L0 = list(range(0, dt - 1))
    R0 = list(range(dt - 1, n))
    F = np.zeros(1 << dt, dtype=np.float64)
    computed = {}
    for mask in range(1 << dt):
        if use_lr_sym:
            rmask = 0
            for b in range(dt):
                if not ((mask >> (dt - 1 - b)) & 1):
                    rmask |= (1 << b)
            if rmask in computed:
                F[mask] = computed[rmask]
                continue
        s = [(mask >> b) & 1 for b in range(dt)]
        Mb = [n + k for k in range(n) if s[(k + 1) // 2] == 1]
        Mbc = [n + k for k in range(n) if s[(k + 1) // 2] == 0]
        A = L0 + Mb; B = R0 + Mbc
        if len(A) <= len(B):
            perm, dA, dB = A + B, 1 << len(A), 1 << len(B)
        else:
            perm, dA, dB = B + A, 1 << len(B), 1 << len(A)
        mat = np.transpose(Vt, perm).reshape(dA, dB)
        G = (mat @ mat.conj().T) if dA <= dB else (mat.conj().T @ mat)
        pur = float(np.sum(np.abs(G) ** 2))
        f0 = (q * q) if s[0] == 1 else q
        f1 = (q * q) if s[dt - 1] == 0 else q
        val = f0 * f1 * pur
        F[mask] = val
        computed[mask] = val
    q2inv = 1.0 / (q * q)
    denom = (q ** 4 - 1.0) ** dt
    Z = np.zeros(dt + 1, dtype=np.float64)
    for y in range(dt + 1):
        tmask = (1 << y) - 1
        val = 0.0
        for mask in range(1 << dt):
            hd = bin(mask ^ tmask).count('1')
            val += F[mask] * ((-q2inv) ** hd)
        Z[y] = val / denom
    return Z


def compute_all_ZW_TI(T_max, u_gate, q=2):
    SWAP = np.array([[1,0,0,0],[0,0,1,0],[0,1,0,0],[0,0,0,1]], dtype=np.complex128)
    lr_sym = bool(np.allclose(SWAP @ u_gate @ SWAP, u_gate))
    class ConstGrid:
        def __getitem__(self, key):
            return u_gate
    grid = ConstGrid()
    Z, W = {}, {}
    for dt in range(1, T_max + 1):
        t0 = time.time()
        z = compute_Z_grid(grid, 0, 0, dt, q=q, use_lr_sym=lr_sym)
        Z[dt] = z
        w = z.copy()
        for s in range(1, dt):
            for yp in range(s + 1):
                for y in range(yp, yp + (dt - s) + 1):
                    w[y] -= W[s][yp] * Z[dt - s][y - yp]
        W[dt] = w
        if dt >= 6:
            print(f"    (dt={dt} done in {time.time()-t0:.1f}s)", flush=True)
    return Z, W


def ising_trotter_gate(dt_step, J=1.0, gz=0.9, gx=1.1):
    h = (J * np.kron(Z_p, Z_p)
         + 0.5 * gz * (np.kron(Z_p, I2) + np.kron(I2, Z_p))
         + 0.5 * gx * (np.kron(X, I2) + np.kron(I2, X)))
    return expm(-1j * dt_step * h)


def kicked_ising_gate(J=1.0, gz=0.9, gx=1.1):
    ux = expm(-1j * 0.5 * gx * X)
    ux2 = np.kron(ux, ux)
    uzz = expm(-1j * (J * np.kron(Z_p, Z_p) + 0.5 * gz * (np.kron(Z_p, I2) + np.kron(I2, Z_p))))
    return ux2 @ uzz @ ux2


def self_dual_kicked_ising():
    ux = expm(-1j * (np.pi / 8) * X)
    ux2 = np.kron(ux, ux)
    uzz = expm(-1j * ((np.pi / 4) * np.kron(Z_p, Z_p) + 0.45 * (np.kron(Z_p, I2) + np.kron(I2, Z_p))))
    return ux2 @ uzz @ ux2


def commutator_norm(u_gate, L=4):
    """Relative commutator ||[U_odd U_even, H]||_F / ||H||_F on periodic L-qubit chain."""
    def embed_2q(op, j):
        # periodic bond (j, (j+1)%L)
        if j < L - 1:
            return np.kron(np.eye(1 << j), np.kron(op, np.eye(1 << (L - j - 2))))
        # wrap bond (L-1, 0)
        res = np.zeros((1 << L, 1 << L), dtype=np.complex128)
        for a in range(2):
            for b in range(2):
                for c in range(2):
                    for d in range(2):
                        # op[(a,b),(c,d)] acts on site L-1 (a<-c) and site 0 (b<-d)
                        val = op[a * 2 + b, c * 2 + d]
                        if abs(val) == 0:
                            continue
                        for mid in range(1 << (L - 2)):
                            row = (b << (L - 1)) | (mid << 1) | a
                            col = (d << (L - 1)) | (mid << 1) | c
                            res[row, col] += val
        return res

    h_bond = (np.kron(Z_p, Z_p)
              + 0.45 * (np.kron(Z_p, I2) + np.kron(I2, Z_p))
              + 0.55 * (np.kron(X, I2) + np.kron(I2, X)))
    H = sum(embed_2q(h_bond, j) for j in range(L))
    U_even = np.eye(1 << L, dtype=np.complex128)
    U_odd = np.eye(1 << L, dtype=np.complex128)
    for j in range(0, L, 2):
        U_even = embed_2q(u_gate, j) @ U_even
    for j in range(1, L, 2):
        U_odd = embed_2q(u_gate, j) @ U_odd
    U_step = U_odd @ U_even
    comm = U_step @ H - H @ U_step
    return float(np.linalg.norm(comm, 'fro') / np.linalg.norm(H, 'fro'))


def self_tests():
    print("=== [1] Self-tests (SWAP, I, Haar E[W(2)]~0, U(1) exact match) ===", flush=True)
    SWAP = np.array([[1,0,0,0],[0,0,1,0],[0,1,0,0],[0,0,0,1]], dtype=np.complex128)
    I4 = np.eye(4, dtype=np.complex128)
    Zs, Ws = compute_all_ZW_TI(2, SWAP)
    Zi, Wi = compute_all_ZW_TI(2, I4)
    assert np.allclose(Zs[2], [0.16, 0.16, 0.16]) and np.allclose(Ws[2], [0.0, -0.16, 0.0])
    assert np.allclose(Zi[2], [0.0, 1.0, 0.0]) and np.allclose(Wi[2], [-0.16, 0.68, -0.16])
    # Cross-check lr_sym=True vs False on Ising_Trotter_dt=0.4 at dt=4
    u_chk = ising_trotter_gate(0.4)
    class CG:
        def __getitem__(self, k): return u_chk
    assert np.allclose(compute_Z_grid(CG(), 0, 0, 4, use_lr_sym=True),
                       compute_Z_grid(CG(), 0, 0, 4, use_lr_sym=False), atol=1e-13)
    print("  SWAP, I dt=2, and LR-symmetry cross-check PASSED")

    rng = np.random.default_rng(123)
    def haar(n):
        z = (rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))) / np.sqrt(2)
        q_, r_ = np.linalg.qr(z)
        return q_ * (np.diag(r_) / np.abs(np.diag(r_)))
    w2h = np.zeros(3); z2u = np.zeros(3); w2u = np.zeros(3)
    for _ in range(400):
        _, w = compute_all_ZW_TI(2, haar(4))
        w2h += w[2]
        uu = np.zeros((4, 4), dtype=np.complex128)
        uu[0, 0] = np.exp(1j * rng.uniform(0, 2 * np.pi))
        uu[3, 3] = np.exp(1j * rng.uniform(0, 2 * np.pi))
        uu[np.ix_([1, 2], [1, 2])] = haar(2)
        z, w = compute_all_ZW_TI(2, uu)
        z2u += z[2]; w2u += w[2]
    print(f"  Haar E[W(2)] (n=400): {np.round(w2h/400, 4)} (expect ~0)")
    print(f"  U(1) E[Z(2)] (n=400): {np.round(z2u/400, 4)} (expect [0.1393, 0.3874, 0.1393])")
    print(f"  U(1) E[W(2)] (n=400): {np.round(w2u/400, 4)} (expect [-0.0207, 0.0674, -0.0207])")


def individual_realizations(T=5, nsamp=160, seed=7):
    print(f"\n=== [4] Individual random-circuit realizations (q=2, T={T}, n_samp={nsamp}) ===", flush=True)
    rng = np.random.default_rng(seed)
    def haar(n):
        z = (rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))) / np.sqrt(2)
        q, r = np.linalg.qr(z)
        return q * (np.diag(r) / np.abs(np.diag(r)))
    def u1_haar():
        u = np.zeros((4, 4), dtype=np.complex128)
        u[0, 0] = np.exp(1j * rng.uniform(0, 2 * np.pi))
        u[3, 3] = np.exp(1j * rng.uniform(0, 2 * np.pi))
        u[np.ix_([1, 2], [1, 2])] = haar(2)
        return u

    nodes = [(t, x) for t in range(T + 1) for x in range(-t, t + 1, 2)]
    idx = {nd: i for i, nd in enumerate(nodes)}
    N = len(nodes)
    for mode in ("haar", "u1"):
        t0 = time.time()
        res_Z = {dt: [] for dt in range(2, T + 1)}
        res_W = {dt: [] for dt in range(2, T + 1)}
        res_R = {dt: [] for dt in range(2, T + 1)}
        for _ in range(nsamp):
            gates = {(tau, p): (haar(4) if mode == "haar" else u1_haar())
                     for tau in range(1, T + 1)
                     for p in range(-T - 2, T + 3) if (p & 1) == (tau & 1)}
            Zmat = np.eye(N)
            for t1 in range(T):
                for x1 in range(-t1, t1 + 1, 2):
                    i = idx[(t1, x1)]
                    for t2 in range(t1 + 1, T + 1):
                        z_arr = compute_Z_grid(gates, t1, x1, t2, q=2)
                        dt = t2 - t1
                        for y in range(dt + 1):
                            x2 = x1 - dt + 2 * y
                            if (t2, x2) in idx:
                                Zmat[i, idx[(t2, x2)]] = z_arr[y]
            Wmat = np.eye(N) - np.linalg.inv(Zmat)
            i0 = idx[(0, 0)]
            for dt in range(2, T + 1):
                xt = 0 if (dt % 2 == 0) else 1
                j = idx[(dt, xt)]
                z = Zmat[i0, j]; w = Wmat[i0, j]
                res_Z[dt].append(z); res_W[dt].append(w); res_R[dt].append(abs(w / z))
        print(f"\n  mode={mode} ({time.time()-t0:.1f}s):")
        print(f"  {'dt':>2} {'x':>2} | {'E[Z]':>10} {'E[W]':>11} {'rmsW/rmsZ':>10} | {'med|W/Z|':>10} {'mean|W/Z|':>10}")
        for dt in range(2, T + 1):
            xt = 0 if (dt % 2 == 0) else 1
            za = np.array(res_Z[dt]); wa = np.array(res_W[dt]); ra = np.array(res_R[dt])
            rZ = float(np.sqrt(np.mean(za ** 2))); rW = float(np.sqrt(np.mean(wa ** 2)))
            print(f"  {dt:2d} {xt:2d} | {np.mean(za):10.4e} {np.mean(wa):+11.4e} {rW/rZ:10.5f} | {np.median(ra):10.5f} {np.mean(ra):10.5f}")


def main():
    do_dt7 = ("--dt7" in sys.argv)
    self_tests()

    models = [
        ("Ising_Trotter_dt=0.2", ising_trotter_gate(0.2), 6),
        ("Ising_Trotter_dt=0.4", ising_trotter_gate(0.4), 7 if do_dt7 else 6),
        ("Ising_Trotter_dt=0.8", ising_trotter_gate(0.8), 7 if do_dt7 else 6),
        ("Ising_Trotter_dt=1.2", ising_trotter_gate(1.2), 6),
        ("Ising_Trotter_dt=1.6", ising_trotter_gate(1.6), 6),
        ("Kicked_Ising_1.0",     kicked_ising_gate(1.0, 0.9, 1.1), 6),
        ("SelfDual_KI_h=0.9",    self_dual_kicked_ising(), 7 if do_dt7 else 6),
    ]
    print("\n=== [2] Approximate energy conservation ||[U_step, H]||_F / ||H||_F (periodic L=4) ===", flush=True)
    for name, u, _ in models:
        print(f"  {name:22s}: {commutator_norm(u, L=4):.6f}", flush=True)

    print("\n=== [3] Exact W/Z for TI Trotterized Mixed-Field Ising vs Kicked Ising Controls ===", flush=True)
    for name, u, tmax in models:
        print(f"\n--- {name} (T_max={tmax}) ---", flush=True)
        Z, W = compute_all_ZW_TI(tmax, u)
        print("dt |    Z(x=0)      W(x=0)  |W/Z|(x=0) |    Z(x=1)   |W/Z|(x=1) |  sum|W|/sumZ |  sumW/sumZ |  max_int|W/Z|", flush=True)
        for dt in range(1, tmax + 1):
            y0 = dt // 2
            y1 = min(dt, y0 + 1)
            z0, w0 = Z[dt][y0], W[dt][y0]
            z1, w1 = Z[dt][y1], W[dt][y1]
            sum_abs = np.sum(np.abs(W[dt])) / np.sum(np.abs(Z[dt]))
            sum_alg = abs(np.sum(W[dt]) / np.sum(Z[dt]))
            mi = max(abs(W[dt][y] / Z[dt][y]) for y in range(1, dt) if abs(Z[dt][y]) > 1e-12) if dt >= 2 else 1.0
            print(f"{dt:2d} | {z0:+.4e} {w0:+.4e} {abs(w0/z0):10.6f} | {z1:+.4e} {abs(w1/z1):10.6f} | {sum_abs:12.6f} | {sum_alg:10.6f} | {mi:13.6f}", flush=True)

    individual_realizations(T=5, nsamp=160, seed=7)


if __name__ == "__main__":
    main()
