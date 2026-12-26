"""Shell-ordered projections and a Gram-matrix implementation of the OMP fit.

For a given reciprocal vector, including both polarizations is equivalent
to including its scalar sine and cosine along each Cartesian coordinate.
The QR factors for smaller balls are prefixes of those for a larger ball.
This avoids storing a dense projected dictionary for each sampled mode.
"""

import numpy as np
import scipy.linalg as la


def _qr(a):
    q, r = la.qr(a, mode="economic", check_finite=False)
    if len(r) != a.shape[1] or np.min(np.abs(np.diag(r))) < 1.0e-6:
        raise ValueError("plane-wave columns are not independent")
    return q


class WaveBank:
    def __init__(self, cfg, kmax):
        N, L = cfg["N"], cfg["L"]
        dk = 2 * np.pi / L
        nmax = int(np.ceil(kmax / dk))
        waves = []
        for ix in range(nmax + 1):
            for iy in range(1 if ix == 0 else -nmax, nmax + 1):
                k = np.hypot(ix * dk, iy * dk)
                if k <= kmax:
                    waves.append((k, ix, iy))
        waves.sort()
        self.k = np.repeat([w[0] for w in waves], 2)
        A = np.empty((N, len(self.k)), order="F")
        T = np.empty((2 * N, len(self.k)), order="F")
        for j, (k, ix, iy) in enumerate(waves):
            phase = (ix * dk) * cfg["x"] + (iy * dk) * cfg["y"]
            sl = slice(2 * j, 2 * j + 2)
            A[:, 2 * j] = np.cos(phase)
            A[:, 2 * j + 1] = np.sin(phase)
            T[0::2, sl] = (-iy * dk / k) * A[:, sl]
            T[1::2, sl] = (ix * dk / k) * A[:, sl]
        self.Q = _qr(A)
        self.T = _qr(T)

    def width(self, k):
        return int(np.searchsorted(self.k, k, side="right"))

    def residual(self, psi, m):
        # Q spans scalar waves. Project the two components independently.
        q = self.Q[:, :m]
        z = psi.reshape(-1, 2)
        return (z - q @ (q.T @ z)).ravel()

    def polarizations(self, psi, m):
        # Rotating all transverse columns clockwise by 90 degrees gives
        # a basis of the longitudinal subspace, with the same Gram matrix.
        rotated = np.empty_like(psi)
        rotated[0::2] = -psi[1::2]
        rotated[1::2] = psi[0::2]
        a = self.T[:, :m].T @ np.column_stack((psi, rotated))
        return tuple(np.sum(a * a, axis=0))


class ProjectedDictionary:
    def __init__(self, D, centers, L, bank):
        self.DT = D.T.tocsr()
        self.centers = centers
        self.L = L
        self.a0 = L / np.sqrt(D.shape[0] / 2)
        self.G = (self.DT @ D).toarray(order="F")
        # B = Q_all^T D in scalar-shell order with interleaved Cartesian axes.
        m = bank.Q.shape[1]
        self.B = np.empty((2 * m, D.shape[1]), order="F")
        self.B[0::2] = (self.DT[:, 0::2] @ bank.Q).T
        self.B[1::2] = (self.DT[:, 1::2] @ bank.Q).T
        self.loss = np.cumsum(self.B**2, axis=0)
        self.size = D.shape[1]
        self.theta = 3.0 * np.log(max(2, self.size)) / (D.shape[0] / 2)

    def fit(self, r, m, max_K=120):
        """OMP on the normalized projected atoms using only needed Gram columns.

        m is the scalar basis width. Each raw projected Gram column is
        (D^T D - B_m^T B_m)[:,j]. U[:,t] contains inner products of all
        normalized atoms with the t-th orthonormalized selected direction.
        """
        M = self.size
        f_res = float(r @ r)
        if M == 0 or f_res < 1e-12:
            return self._result([], [], [], 0.0, f_res)
        B = self.B[: 2 * m]
        norm2 = self.G.diagonal() - (self.loss[2 * m - 1] if m else 0.0)
        allowed = norm2 > 0.35**2
        inv = np.zeros(M)
        inv[allowed] = 1.0 / np.sqrt(norm2[allowed])
        # r is orthogonal to the plane-wave basis.
        corr0 = (self.DT @ r) * inv
        corr = corr0.copy()
        U = np.empty((M, min(M, max_K)), order="F")
        Gcols = np.empty_like(U, order="F")
        sel = []
        for _ in range(min(M, max_K)):
            scores = np.where(allowed, np.abs(corr), -1.0)
            j = int(np.argmax(scores))
            if scores[j] < 0:
                break
            allowed[j] = False
            t = len(sel)
            v = U[j, :t].copy()
            vn2 = 1.0 - v @ v
            if vn2 < 0.35**2:
                continue
            gain = corr[j] ** 2 / vn2
            if gain < self.theta * f_res:
                break
            g = (self.G[:, j] - B.T @ B[:, j]) * inv[j] * inv
            Gcols[:, t] = g
            U[:, t] = (g - U[:, :t] @ v) / np.sqrt(vn2)
            corr -= (corr[j] / np.sqrt(vn2)) * U[:, t]
            sel.append(j)
            delta = self.centers - self.centers[j]
            delta -= self.L * np.rint(delta / self.L)
            allowed &= (np.sum(delta * delta, axis=1) >= (2.0 * self.a0) ** 2) & (np.abs(g) <= 0.45)
        K = len(sel)
        if K == 0:
            return self._result([], [], [], 0.0, f_res)
        G = Gcols[sel, :K]
        b = corr0[sel]
        gram = G + 1e-12 * np.eye(K)
        c = la.solve(gram, b, assume_a="pos")
        weights = c * c / np.diag(la.inv(gram))
        fitted = float(2 * b @ c - c @ (G @ c))
        if not -1e-10 <= fitted <= f_res + 1e-10:
            raise ArithmeticError("fit violates norm bounds")
        return self._result(sel, c, weights, fitted, f_res - fitted)

    def _result(self, sel, c, w, fitted, unexpl):
        eff = float(np.sum(w) ** 2 / np.dot(w, w)) if sel else 0.0
        return dict(
            K_omp=len(sel),
            K_eff_omp=eff,
            sel_idx=sel,
            coef=list(c),
            weights=list(w),
            f_qlv=fitted,
            f_unexpl=unexpl,
        )
