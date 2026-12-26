"""Independent small-instance SDP reference in polarization coordinates.

Find primal/dual witnesses with a dense Newton iteration. Accuracy comes from
checking the witnesses in verify.py, never from Newton stopping conditions.
"""

import numpy as np
import scipy.linalg as la
import scipy.sparse.linalg as sla

from maxwell_qcqp import build_2d_tm_qcqp


def polarization(prob):
    design = prob["design_idx"]
    G = sla.splu(prob["Lbg"].tocsc())
    R = np.zeros((prob["n"], len(design)), dtype=complex)
    R[design, np.arange(len(design))] = 1
    R = G.solve(R)
    A = np.eye(len(design)) - prob["sc"] * R[design]
    h = prob["sc"] * prob["E_vac"][design]
    q = R.conj().T @ prob["c_obj"]
    return A, h, q


def herm(M):
    return (M + M.conj().T) / 2


def directions(A, h):
    # Constraints are Herm(U_j^H V_j), including the normalizing equality.
    m = len(h)
    U, V = np.zeros((2, 2 * m + 1, m + 1), dtype=complex)
    U[:m, :m] = U[m : 2 * m, :m] = np.eye(m)
    V[:m, :m] = A
    V[:m, m] = -h
    V[m : 2 * m] = -1j * V[:m]
    U[-1, -1] = V[-1, -1] = 1
    return U, V


def slack(y, A, h, q):
    m = len(h)
    d = y[:m] - 1j * y[m : 2 * m]
    Z = np.empty((m + 1, m + 1), complex)
    Z[:m, :m] = herm(d[:, None] * A)
    Z[:m, m] = -(d * h + q) / 2
    Z[m, :m] = Z[:m, m].conj()
    Z[m, m] = y[-1] - 1
    return Z


def newton(prob, last_mu=1e-10, verbose=False):
    """Use the barrier on the entire augmented dual slack.

    With R = mu Z^{-1}, Newton's equation is
       <B_i, R (sum_j dx_j B_j) R> = <B_i, R> - b_i,
    with trial step dy = mu dx. R - R dZ(dx) R then satisfies the
    equalities to first order. A few projections remove numerical error.
    """
    A, h, q = polarization(prob)
    m = len(q)
    U, V = directions(A, h)
    d0 = 1j / prob["sc"]
    y = np.r_[np.full(m, d0.real), np.full(m, -d0.imag), 1.0]
    Z = slack(y, A, h, q)
    g = Z[:-1, -1]
    y[-1] += np.vdot(g, la.solve(Z[:-1, :-1], g, assume_a="pos")).real + 1
    eye = np.eye(m + 1)
    b = np.zeros_like(y)
    b[-1] = 1
    mu = 1.0
    iters = 0
    while True:
        for step in range(80):
            iters += 1
            Z = slack(y, A, h, q)
            L = la.cholesky(Z, lower=True)
            obj = y[-1] - 2 * mu * np.log(L.diagonal().real).sum()
            R = herm(la.cho_solve((L, True), mu * eye))
            UR = U @ R
            VR = V @ R
            P, Q, W = UR @ U.conj().T, VR @ U.conj().T, VR @ V.conj().T
            rhs = np.diag(Q).real - b
            K = (Q * Q.T + W * P.T).real / 2
            K = (K + K.T) / 2

            def solve_K(r):
                try:
                    return la.cho_solve(la.cho_factor(K), r)
                except la.LinAlgError:
                    return la.lstsq(K, r, cond=2e-15)[0]

            dx = solve_K(rhs)
            decrement = np.dot(dx, rhs)
            if decrement < max(1e-14, (1e-14 / mu) ** 2):
                break
            alpha = 1.0
            accepted = False
            for _ in range(50):
                ty = y + alpha * mu * dx
                try:
                    C = la.cholesky(slack(ty, A, h, q), lower=True)
                except la.LinAlgError:
                    alpha *= 0.5
                    continue
                tval = ty[-1] - 2 * mu * np.log(C.diagonal().real).sum()
                if tval <= obj - 0.01 * alpha * mu * decrement + 1e-14 * abs(obj):
                    accepted = True
                    break
                alpha *= 0.5
            if not accepted or np.array_equal(y, ty):
                break
            y = ty
        if verbose:
            print(
                "mu=%.2g it=%d U=%.12g resid=%.3g decrement=%.3g"
                % (mu, step + 1, y[-1], np.max(abs(rhs)), decrement)
            )
        if mu <= last_mu:
            break
        mu = max(last_mu, mu / 5)

    # Project using the last local metric. Each correction is formed as
    # (U R)^H diag(dx) (V R), avoiding ill-conditioned R dZ R products.
    X = R.copy()
    for _ in range(6):
        r = np.einsum("ij,ij->i", V @ X, U.conj()).real - b
        X -= herm(UR.conj().T @ (solve_K(r)[:, None] * VR))
    T = herm(X[:-1, :-1])
    mean = np.conj(np.diag(A @ T) / h)
    lo = 1 + np.vdot(q, mean).real
    eig = la.eigvalsh(T - np.outer(mean, mean.conj()))[0]
    if verbose:
        print("projected L=%.12g gap=%.4g lambda=%.4g" % (lo, y[-1] - lo, eig))
    return dict(T=T, y=y[:-1], raw_lower=lo, raw_upper=y[-1], eig=eig, steps=iters, mu=mu)


if __name__ == "__main__":
    import sys

    for N in map(int, sys.argv[1:]):
        r = newton(build_2d_tm_qcqp(N), verbose=True)
        print("N", N, {k: v for k, v in r.items() if k not in ["T", "y"]})
