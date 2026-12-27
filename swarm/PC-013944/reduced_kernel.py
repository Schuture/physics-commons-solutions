"""Smaller representation of the submitted Q=0 even-frequency pairing solver.

Use for numerical checks and density scans. The reference implementation is
pairing_solver.dynamical_phonon_lge_realistic. Nothing here is fitted to its
output. See test_reduction.py for a comparison on actual contours.

For the point order of extract_symmetrized_fs, write a point as (a,s), where
s=0,...,5 advances the angle by pi/3. At fixed C3 label m and odd parity,
a normalized orbit vector has components d_s/sqrt(6), with d_0=1,
d_(s+2)=exp(2*pi*i*m/3)*d_s, d_(s+3)=-d_s. The interaction maps into this
subspace. In each frequency block use the nonzero spectrum of
  sqrt(chi) U V U^H sqrt(chi)  =: A B
via B A, with U made of these orbit vectors. The reduced Cooper factor
U^H chi U is the average of chi at k and -k. In particular we evaluate
both Z factors separately BEFORE averaging. We do not assume Z(k)=Z(-k).

For H positive frequencies let V_l, 0 <= l < 2H, denote the reduced
interaction at bosonic index l. Even extension of the argument about
j=-1/2 gives sum_j (V_|i-j| + V_(i+j+1)) y_j for i,j = 0,...,H-1.
The DCT-II on the zero-padded 2H samples of y implements that extension.
The multiplier is V_0 + 2 sum_{l=1}^{2H-1} V_l cos(pi*l*k/(2H)),
computed with a DCT-I (the unused V_2H endpoint is zero).
"""
import math

import numpy as np
from scipy.fft import dct, idct
from scipy.sparse.linalg import LinearOperator, eigsh

from swmc_hartree import G0_PH, HBAR_VS

K_TO_EV = (1. / 11.60451812) * .001


def _cumulative_Z(v, H):
    # v_l = sum_j |F_ij|^2 K_l w_j (g factored out).
    # Sum v_|i-j| - v_(i+j+1), j in [0,H). Partial sums start at l=1.
    partial = np.cumsum(v, axis=0) - v[0]
    val = v[0] + 2 * partial[:H] + partial[H-1::-1] - partial[H:]
    return val / (2 * np.arange(H)[:, None] + 1)


class Kernel:
    """Q=0 geometry shared by all frequencies, channels and couplings."""

    def __init__(self, fs):
        N = fs["n_pts"]
        if N < 6 or N % 6:
            raise ValueError("Expected six-point orbits")
        indices = np.arange(N).reshape(-1, 6)
        np.testing.assert_array_equal(fs["pair_idx"], np.roll(indices, -3, axis=1).ravel())
        np.testing.assert_array_equal(fs["c3_idx"], np.roll(indices, -2, axis=1).ravel())
        self.M = N // 6
        self.w = fs["wk"][::6]
        self.delta = fs["delta_eV"][::6]
        self.O0 = math.sqrt(2.) * HBAR_VS * 1.e-3 * float(np.sqrt(np.mean(fs["r"]**2)))
        k = fs["kx"] + 1j * fs["ky"]
        q = np.abs(k[::6, None] - k[None, :])
        self.ph2 = (HBAR_VS * 1.e-3 * q)**2
        u, v = fs["u_p"], fs["u_m"]
        fp = u[::6].conj() @ u.T
        fm = v[::6].conj() @ v.T
        self.pair = (fp * fm).reshape(self.M, self.M, 6)
        self.normal = [np.abs(f)**2 * fs["wk"][None, :] for f in (fp, fm)]

    def _phase(self, m):
        z = np.exp(2j * np.pi * m / 3)
        return np.array([1., -z*z, z, -1., z*z, -z])

    def static(self, m=1, g=G0_PH):
        """Odd static eigenvalue with unit susceptibility, for cross-checks."""
        V = g * np.einsum("ijs,s->ij", self.pair, self._phase(m))
        sw = np.sqrt(self.w)
        B = sw[:, None] * V * sw[None, :]
        return float(np.linalg.eigvalsh(.5 * (B + B.conj().T))[-1])

    def solve(self, T=.1, g=G0_PH, m=1, cap=180, cutoff=5.5, with_Z=True):
        """Same convention as the reference solver. Set cap=None for no clipping."""
        e = T * K_TO_EV
        H = max(math.ceil(cutoff * self.O0 / (2 * math.pi * e)), 20)
        if cap is not None:
            H = min(cap, H)
        M = self.M
        v = np.empty((2, 2 * H, M))
        V = np.zeros((2 * H + 1, M, M), dtype=complex)
        w = self.pair * self._phase(m)
        # Keep temporaries small even when testing a fine contour.
        batch = max(1, min(64, 1000000 // self.ph2.size))
        for i in range(0, 2 * H, batch):
            j = min(i + batch, 2 * H)
            nu2 = (2 * np.pi * np.arange(i, j) * e)**2
            if i == 0:
                nu2[0] = 1.0   # overwrite the zero-transfer block explicitly
            A = self.ph2[None, :, :] / (self.ph2[None, :, :] + nu2[:, None, None])
            if i == 0:
                A[0] = 1.
            if with_Z:
                for s in (0, 1):
                    v[s, i:j] = np.einsum("lij,ij->li", A, self.normal[s])
            # On an odd gap the direct minus exchange combination divided
            # by two equals the direct interaction on the full orbit.
            block = g * np.einsum("lijs,ijs->lij", A.reshape(j-i, M, M, 6), w)
            V[i:j] = .5 * (block + block.conj().transpose(0, 2, 1))
        wn = (2 * np.arange(H)[:, None] + 1) * np.pi * e
        chi = np.zeros((H, M))
        for s in (0, 1):
            zw = (1. + g * _cumulative_Z(v[s], H)) * wn if with_Z else wn
            chi += .5 * np.pi * e * zw / (zw**2 + self.delta[None, :]**2) * self.w
        S = np.sqrt(chi)
        mult = dct(V, type=1, axis=0, workers=1, overwrite_x=True)[:2*H]

        def mv(x):
            y = dct(S * x.reshape(H, M), type=2, n=2*H, axis=0, workers=1)
            z = np.einsum("lij,lj->li", mult, y)
            return (S * idct(z, type=2, axis=0, workers=1)[:H]).ravel()

        size = H * M
        operator = LinearOperator((size, size), matvec=mv, dtype=np.complex128)
        # Deterministic start, explicit residual in addition to ARPACK tolerance.
        rng = np.random.default_rng(13944)
        x0 = rng.normal(size=size) + 1j * rng.normal(size=size)
        val, vec = eigsh(operator, k=1, which="LA", tol=1e-8, maxiter=300, v0=x0)
        residual = float(np.linalg.norm(mv(vec[:, 0]) - val[0] * vec[:, 0]))
        if residual > 1e-6 * max(1., abs(val[0])):
            raise ArithmeticError(f"large eigenpair residual {residual}")
        result = dict(T_K=T, m=m, g=g, cap=cap, target=cutoff, mu_Z=float(val[0]), Nh=H,
                    M_odd=M, Lambda_actual_over_O0=float(wn[-1, 0] / self.O0),
                    O0_meV=self.O0 * 1e3, residual=residual)
        if not with_Z:
            result["mu_noZ"] = result.pop("mu_Z")
        return result
