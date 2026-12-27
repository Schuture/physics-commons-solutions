"""Dense 2-by-2 semidefinite QP subsolver for fast heuristic searches.
No part of this code is used by the checker.
"""

import numpy as np
from scipy.linalg import cho_factor, cho_solve, solve_triangular
from math import sqrt


def det(A):
    return A[:, 0, 0] * A[:, 1, 1] - A[:, 0, 1] * A[:, 1, 0]


def tr(A):
    return A[:, 0, 0] + A[:, 1, 1]


def inv(A, d):
    z = np.empty_like(A)
    z[:, 0, 0] = A[:, 1, 1]
    z[:, 1, 1] = A[:, 0, 0]
    z[:, 0, 1] = -A[:, 0, 1]
    z[:, 1, 0] = -A[:, 1, 0]
    return z / d[:, None, None]


def sym(A):
    return A + A.transpose(0, 2, 1)


def rhs(F, x):
    v = F @ x
    r = np.empty((len(v), 2, 2))
    r[:, 0, 0] = v[:, 0]
    r[:, 1, 1] = v[:, 1]
    r[:, 0, 1] = r[:, 1, 0] = 0.5 * v[:, 2]
    return r


def pack(X):
    return np.stack([X[:, 0, 0], X[:, 1, 1], X[:, 1, 0]], axis=1).reshape(-1)


def step(Si, D, u, e):
    # bound via largest eigenvalue of -Si*D
    H = Si @ D
    t = tr(H) * 0.5
    r = np.sqrt(np.maximum(t * t - det(H), 0)) - t
    return 1 / max(1.0, r.max(), np.max(-e / u))


def valdir(FF, GG, y):
    x = y[:-1].copy()
    n = np.linalg.norm(x)
    if n > 0:
        x /= n
    M = FF[:, :, :-1] @ x
    return min(
        np.min(GG[:, :-1] @ x), 0.5 * np.min(M[:, 0] + M[:, 1] - np.hypot(M[:, 0] - M[:, 1], M[:, 2]))
    ), x


def solve(
    ev,
    od,
    scale=1,
    tol=1.0e-6,
    verbose=False,
    maxit=50,
    base=None,
    equilibrate=False,
    patience=25,
    cap=None,
    cap_stop=0.92,
    zeros=0,
    **kwargs,
):
    # minimize |x|^2/2-scale*t  s.t.  M(x)-tI >= 0 and Bx-t>=0
    n = od.shape[-1] + 1
    F = np.empty((len(ev), 3, n))
    F[:, :, :-1] = ev
    F[:, :, -1] = [-1, -1, 0]
    if cap is not None:
        assert base is not None and cap > 0.0
        od = np.vstack([od, np.zeros((1, n - 1))])
    G = np.c_[od, -np.ones(len(od))]
    A = F.reshape(-1, n)
    if zeros:
        # Columns preceding the odd-channel leg are zero on all but the
        # identity rows of G. The whitening factors are upper triangular.
        m0 = 1 + np.max(np.flatnonzero(np.any(G[:, :zeros] != 0, axis=1)), initial=-1)
    dl = 2 * len(F) + len(G)
    S = np.tile(np.eye(2), (len(F), 1, 1))
    u = np.ones(len(G))
    z = u * scale / dl
    Z = S * scale / dl
    y = np.zeros(n)
    y[-1] = -1.0
    if base is not None:
        # Projection onto the newly sampled region, with a margin reward.
        y[:-1] = base
        y[-1] = 0.0
        sv = rhs(F, y)
        lo = min(
            (G @ y).min(), 0.5 * np.min(tr(sv) - np.hypot(sv[:, 0, 0] - sv[:, 1, 1], 2 * sv[:, 0, 1]))
        )
        y[-1] = min(-1.0e-8, lo * 2.0)
        if cap is not None:
            y[-1] = min(-cap, lo * 1.6)
        S = rhs(F, y)
        u = G @ y
        if cap is not None:
            u[-1] += cap
        Zi = inv(S, det(S))
        zi = 1 / u
        mult = scale / (tr(Zi).sum() + zi.sum())
        z = zi * mult
        Z = Zi * mult
    val = -1e20
    best = y[:-1]
    W = np.empty((len(F), 3, 3))
    bad = 0
    A0, G0, F0 = A, G, F
    if zeros:
        G = G.copy()
    X = None
    rebase = False
    for k in range(maxit):
        if rebase:
            Xt = np.eye(n) if X is None else X.T
            X = solve_triangular(chol[0], Xt, trans=1, check_finite=False).T
            if zeros:
                G[:m0] = G0[:m0] @ X
                G[m0:, zeros:] = G0[m0:, zeros:] @ X[zeros:, zeros:]
            else:
                G = G0 @ X
            A = A0 @ X
            F = A.reshape(-1, 3, n)
            XT = X[:-1].T @ X[:-1]
            if verbose:
                print("  rebase", np.max(abs(X)))
        dS = det(S)
        dZ = det(Z)
        if min(dS.min(), dZ.min(), z.min(), u.min()) <= 0:
            break
        sd = np.sqrt(dS * dZ)
        trSZ = tr(S @ Z)
        mu = (trSZ.sum() + u @ z) / dl
        Si = inv(S, dS)
        Zi = inv(Z, dZ)
        D = (Z + sd[:, None, None] * Si) / np.sqrt(trSZ + 2 * sd)[:, None, None]
        r = z / u
        a, b, c = D[:, 0, 0], D[:, 1, 1], D[:, 0, 1]
        if equilibrate:
            # Use a square root to form the normal equations.
            v = np.sqrt(np.sqrt(dZ / dS))
            t = np.sqrt(a + b + 2 * v)
            a, b, c = (a + v) / t, (b + v) / t, c / t
            W[:, 0, 0] = a * a
            W[:, 0, 1] = c * c
            W[:, 0, 2] = a * c
            W[:, 1, 0] = c * c
            W[:, 1, 1] = b * b
            W[:, 1, 2] = b * c
            W[:, 2, 0] = sqrt(2) * a * c
            W[:, 2, 1] = sqrt(2) * b * c
            W[:, 2, 2] = (a * b + c * c) / sqrt(2)
            E = (W @ F).reshape(-1, n)
            U = G * np.sqrt(r)[:, None]
            if zeros:
                H = E.T @ E
                H += U[:m0].T @ U[:m0]
                Gs = U[m0:, zeros:]
                H[zeros:, zeros:] += Gs.T @ Gs
            else:
                H = E.T @ E + U.T @ U
        else:
            W[:, 0, 0] = a * a
            W[:, 0, 1] = W[:, 1, 0] = c * c
            W[:, 0, 2] = W[:, 2, 0] = a * c
            W[:, 1, 1] = b * b
            W[:, 1, 2] = W[:, 2, 1] = b * c
            W[:, 2, 2] = (a * b + c * c) * 0.5
            H = A.T @ (W @ F).reshape(-1, n) + G.T @ (G * r[:, None])
        if X is None:
            H.flat[:: n + 1] += 1.0
            H[-1, -1] -= 1.0
        else:
            H += XT
        reg = max(np.max(np.diag(H)) * 1.0e-15, 1.0e-17)
        # keep a small regularization in the gradient step
        try:
            chol = cho_factor(H, check_finite=False)
        except np.linalg.LinAlgError:
            H.flat[:: n + 1] += reg
            try:
                chol = cho_factor(H, check_finite=False)
            except np.linalg.LinAlgError:
                break
        if equilibrate:
            rebase = np.max(np.diag(H)) > 2.0e7 * np.min(np.diag(chol[0])) ** 2
        c0 = -y
        c0[-1] = scale
        if base is not None:
            c0[:-1] += base
        if X is not None:
            c0 = X.T @ c0
        dy = cho_solve(chol, c0, check_finite=False)
        dp = rhs(F, dy)
        du = G @ dy
        dz = -z - r * du
        dY = -Z - D @ dp @ D
        ap = step(Si, dp, u, du)
        ad = step(Zi, dY, z, dz)
        rho = (tr((S + ap * dp) @ (Z + ad * dY)).sum() + (u + ap * du) @ (z + ad * dz)) / (dl * mu)
        sc = min(1, max(0, rho)) ** 3
        mu2 = sc * mu
        c1 = mu2 / u - du * dz / u
        # NT corrected complementarity
        C = sym(D @ dp @ dY)
        T = Si @ inv(D, det(D))
        R = (
            mu2 * Si
            - (C + sd[:, None, None] * (T @ C @ T.transpose(0, 2, 1)))
            / (2 * tr(D @ S))[:, None, None]
        )
        dy = cho_solve(chol, c0 + G.T @ c1 + A.T @ pack(R), check_finite=False)
        dp = rhs(F, dy)
        du = G @ dy
        dY = R - Z - D @ dp @ D
        dz = c1 - z - r * du
        ap = 0.985 * step(Si, dp, u, du)
        ad = 0.985 * step(Zi, dY, z, dz)
        if X is not None:
            dy = X @ dy
        y += ap * dy
        Z += ad * dY
        z += ad * dz
        Z = 0.5 * sym(Z)
        # maintain primal feasibility
        S = rhs(F0, y)
        u = G0 @ y
        if cap is not None:
            u[-1] += cap
        value, x = valdir(F0, G0 if cap is None else G0[:-1], y)
        if value > val:
            best = x
            val = value
            bad = 0
        else:
            bad += 1
        if verbose:
            res = A0.T @ pack(Z) + G0.T @ z
            res[-1] += scale
            res[:-1] -= y[:-1]
            if base is not None:
                res[:-1] += base
            print(
                "%2d val %.7g mu %.3g t %.3g ny %.3g ap %.3g ad %.3g reg %.2g rd %.2g"
                % (k, value, mu, y[-1], np.linalg.norm(y[:-1]), ap, ad, reg, np.linalg.norm(res))
            )
        if cap is not None and val > cap_stop * cap:
            break
        if val > 0 and (mu * dl < tol * y[-1] * scale or (bad > 1 and value > 0.8 * val)):
            break
        if bad > 5 and val < 0 and k > patience:
            break
    return best, val, "dense", k + 1


if __name__ == "__main__":
    import oracle as O, time, sys

    n, h = map(int, sys.argv[1:3])
    b = list(map(float, sys.argv[3:7]))
    g = O.Template(n, h, step=0.003)
    o = O.Exchange(g, b)
    ev, od = o.sub(o.E[0].samp, o.O[0].samp)
    t = time.time()
    print(solve(ev, od, verbose=True)[1:], time.time() - t)
    t = time.time()
    O.qp = solve
    v, l, x, j, dt = O.search(o, True, keep=1.0e9, scale=1, tol=1.0e-3)
    print(v, l, j, dt)
