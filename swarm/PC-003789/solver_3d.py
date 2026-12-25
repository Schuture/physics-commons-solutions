#!/usr/bin/env python3
"""
3D periodic Fourier pseudospectral solver for the Einstein-scalar ADM constraint
equations on T^3 = [0, L)^3 with:
  - arbitrary smooth periodic unit-determinant conformal 3-metric gamma_bar_ij,
  - genuinely transverse-traceless extrinsic curvature A_TT^ij (D_bar_j A_TT^ij = 0),
  - independently prescribed scalar field phi(x) and normal momentum Pi(x) = n^mu d_mu phi
    (including nonzero net momentum P_i = int S_i d^3x != 0 and optional winding scalar).

Supports BOTH:
  - non-CF CTT  (fix K, solve for (psi, W^i) via matrix-free Newton-GMRES),
  - non-CF CTTK (fix psi, solve for (K, W^i) with K = s * sqrt(...) eliminated algebraically),
plus exact covariant York TT projection and independent physical ADM residual + Weyl diagnostics.

Units: G = c = 1 (kappa = 8*pi), signature (-,+,+,+), K_ij = -(1/2) L_n gamma_ij.
"""
import numpy as np
from scipy.linalg import expm
from scipy.sparse.linalg import LinearOperator, gmres


class SpectralTorus3D:
    def __init__(self, N, L=2.0 * np.pi):
        self.N = N
        self.L = L
        self.dx = L / N
        x1 = np.linspace(0.0, L, N, endpoint=False)
        self.X, self.Y, self.Z = np.meshgrid(x1, x1, x1, indexing="ij")
        k1 = 2.0 * np.pi * np.fft.fftfreq(N, d=self.dx)
        self.KX, self.KY, self.KZ = np.meshgrid(k1, k1, k1, indexing="ij")
        self.K = (self.KX, self.KY, self.KZ)
        self.K2 = self.KX ** 2 + self.KY ** 2 + self.KZ ** 2
        self.K2_safe = np.where(self.K2 == 0.0, 1.0, self.K2)

    def d(self, f, axis):
        return np.fft.ifftn(1j * self.K[axis] * np.fft.fftn(f)).real

    def d2(self, f, a, b):
        return np.fft.ifftn(-(self.K[a] * self.K[b]) * np.fft.fftn(f)).real

    def lap_flat(self, f):
        return np.fft.ifftn(-self.K2 * np.fft.fftn(f)).real

    def grad(self, f):
        fh = np.fft.fftn(f)
        return np.array([np.fft.ifftn(1j * self.K[a] * fh).real for a in range(3)])

    def inv_flat_delta_L(self, rhs):
        """Solve (Delta_L^flat W)_i = rhs_i on zero-mean periodic fields."""
        rh = np.array([np.fft.fftn(rhs[i]) for i in range(3)])
        kdotr = self.KX * rh[0] + self.KY * rh[1] + self.KZ * rh[2]
        wh = np.empty_like(rh)
        for i in range(3):
            wh[i] = -(rh[i] - 0.25 * self.K[i] * kdotr / self.K2_safe) / self.K2_safe
            wh[i, 0, 0, 0] = 0.0
        return np.array([np.fft.ifftn(wh[i]).real for i in range(3)])

    def inv_flat_helmholtz(self, rhs, c=1.0):
        """Solve (8 * lap_flat - c) u = rhs."""
        denom = -8.0 * self.K2 - c
        return np.fft.ifftn(np.fft.fftn(rhs) / denom).real


def build_metric_geometry(grid: SpectralTorus3D, g: np.ndarray):
    """
    Given a smooth periodic SPD 3-metric g of shape (3, 3, N, N, N), compute:
      ginv, detg, sqrtg, Gamma[k,i,j], Ric[i,j], R.
    """
    N = grid.N
    # Vectorized 3x3 inverse and determinant via explicit adjugate
    gm = np.moveaxis(g, (0, 1), (-2, -1))  # (N,N,N,3,3)
    detg = np.linalg.det(gm)
    if np.any(detg <= 0.0):
        raise ValueError(f"Metric not positive definite: min det = {detg.min()}")
    ginvm = np.linalg.inv(gm)
    ginv = np.moveaxis(ginvm, (-2, -1), (0, 1))
    sqrtg = np.sqrt(detg)

    # First derivatives dg[a, i, j] = d_a g_{ij}
    dg = np.empty((3, 3, 3, N, N, N))
    for i in range(3):
        for j in range(i, 3):
            gr = grid.grad(g[i, j])
            dg[:, i, j] = gr
            dg[:, j, i] = gr

    # dg[a, b, c] = d_a g_{bc}
    # Gamma[k, i, j] = 0.5 * ginv[k, l] * (dg[j, l, i] + dg[i, l, j] - dg[l, i, j])
    bracket = (
        np.transpose(dg, (1, 2, 0, 3, 4, 5))  # (l, i, j) -> dg[j, l, i]
        + np.transpose(dg, (1, 0, 2, 3, 4, 5))  # (l, i, j) -> dg[i, l, j]
        - dg  # (l, i, j) -> dg[l, i, j]
    )
    Gamma = 0.5 * np.einsum("kl...,lij...->kij...", ginv, bracket)

    # dGamma[k, i, j] = d_k Gamma^k_{ij}
    # Ric_{ij} = d_k Gamma^k_{ij} - d_j Gamma^k_{ik} + Gamma^k_{kl} Gamma^l_{ij} - Gamma^k_{jl} Gamma^l_{ik}
    d_k_G_kij = np.zeros((3, 3, 3, N, N, N))
    for k in range(3):
        for i in range(3):
            for j in range(i, 3):
                val = grid.d(Gamma[k, i, j], k)
                d_k_G_kij[k, i, j] = val
                d_k_G_kij[k, j, i] = val
    trG = np.einsum("kik...->i...", Gamma)  # Gamma^k_{ik} = d_i ln sqrt(g)
    d_j_trG = np.empty((3, 3, N, N, N))
    for i in range(3):
        d_j_trG[i] = grid.grad(trG[i])  # (i, j) = d_j trG_i
    term1 = np.sum(d_k_G_kij, axis=0)
    term2 = -d_j_trG
    term3 = np.einsum("l...,lij...->ij...", trG, Gamma)
    term4 = -np.einsum("kjl...,lik...->ij...", Gamma, Gamma)
    Ric = term1 + term2 + term3 + term4
    Ric = 0.5 * (Ric + np.transpose(Ric, (1, 0, 2, 3, 4)))
    R = np.einsum("ij...,ij...->...", ginv, Ric)
    return {
        "g": g,
        "ginv": ginv,
        "detg": detg,
        "sqrtg": sqrtg,
        "Gamma": Gamma,
        "Ric": Ric,
        "R": R,
    }


def metric_from_traceless_log(grid: SpectralTorus3D, H: np.ndarray):
    """Return unit-determinant SPD metric g = matrix_exp(H) for symmetric traceless H of shape (3,3,N,N,N)."""
    N = grid.N
    Hm = np.moveaxis(H, (0, 1), (-2, -1))
    # Enforce exact symmetry and tracelessness
    Hm = 0.5 * (Hm + np.swapaxes(Hm, -1, -2))
    tr = np.trace(Hm, axis1=-2, axis2=-1)[..., None, None]
    Hm = Hm - (tr / 3.0) * np.eye(3)
    gm = np.empty_like(Hm)
    flat_H = Hm.reshape(-1, 3, 3)
    flat_g = gm.reshape(-1, 3, 3)
    # Eigendecomposition for symmetric matrix exp (much faster and exact)
    vals, vecs = np.linalg.eigh(flat_H)
    evals = np.exp(vals)
    flat_g[:] = np.einsum("...ik,...k,...jk->...ij", vecs, evals, vecs)
    return np.moveaxis(gm, (-2, -1), (0, 1))


def conformal_killing_op(grid: SpectralTorus3D, geom: dict, W: np.ndarray):
    """Compute (L_bar W)^{ij} = D^i W^j + D^j W^i - (2/3) g^{ij} D_k W^k."""
    N = grid.N
    ginv = geom["ginv"]
    Gamma = geom["Gamma"]
    dW = np.empty((3, 3, N, N, N))  # dW[m, j] = d_m W^j
    for j in range(3):
        dW[:, j] = grid.grad(W[j])
    DW = dW + np.einsum("jmk...,k...->mj...", Gamma, W)  # D_m W^j
    divW = np.einsum("mm...->...", DW)
    LW = np.einsum("im...,mj...->ij...", ginv, DW) + np.einsum("jm...,mi...->ij...", ginv, DW)
    LW -= (2.0 / 3.0) * ginv * divW[None, None]
    return 0.5 * (LW + np.swapaxes(LW, 0, 1))


def div_sym_tensor_up(grid: SpectralTorus3D, geom: dict, A: np.ndarray):
    """Compute D_j A^{ij} for symmetric tensor A^{ij}."""
    N = grid.N
    Gamma = geom["Gamma"]
    trG = np.einsum("jjk...->k...", Gamma)
    out = np.zeros((3, N, N, N))
    for i in range(3):
        for j in range(3):
            out[i] += grid.d(A[i, j], j)
    out += np.einsum("ijk...,kj...->i...", Gamma, A) + np.einsum("k...,ik...->i...", trG, A)
    return out


def vector_laplacian(grid: SpectralTorus3D, geom: dict, W: np.ndarray):
    """Compute (Delta_L W)^i = D_j (L W)^{ij}."""
    return div_sym_tensor_up(grid, geom, conformal_killing_op(grid, geom, W))


def cov_laplacian(grid: SpectralTorus3D, geom: dict, f: np.ndarray):
    """Compute D_bar^2 f = (1/sqrt(g)) d_i (sqrt(g) g^{ij} d_j f)."""
    gf = grid.grad(f)
    flux = geom["sqrtg"][None] * np.einsum("ij...,j...->i...", geom["ginv"], gf)
    div = sum(grid.d(flux[i], i) for i in range(3))
    return div / geom["sqrtg"]


def solve_vector_laplacian(grid: SpectralTorus3D, geom: dict, rhs: np.ndarray,
                           tol=1e-12, reg=0.0, maxiter=400):
    """
    Solve (Delta_L W - reg * W)^i = rhs^i using GMRES preconditioned by flat Delta_L^{-1}.
    When reg = 0 and CKV = {0}, solves the exact invertible system!
    For flat or symmetric metrics with CKVs, set reg=0 and project rhs orthogonal to constants
    (or pass a tiny regularization only if testing singular fallback).
    """
    N = grid.N
    size = 3 * N ** 3
    b = rhs.reshape(size)
    # If flat-like preconditioner needs zero-mean protection on the k=0 mode:
    use_zero_mean_shift = (reg == 0.0)
    # Measure lowest-mode action for preconditioning constant mode
    c_scale = max(float(np.linalg.norm(b)) / np.sqrt(size), 1.0)
    if use_zero_mean_shift:
        # Estimate diagonal action on constant basis vectors e_0, e_1, e_2
        diag_const = np.zeros(3)
        for a in range(3):
            ea = np.zeros((3, N, N, N))
            ea[a] = 1.0
            res_ea = vector_laplacian(grid, geom, ea)
            diag_const[a] = float(np.mean(res_ea[a]))
        # Use exact metric-weighted symmetric 3x3 constant-mode Galerkin block S3_ab = <e_a, g_bar Delta_L e_b>
        G3 = np.zeros((3, 3))
        for a in range(3):
            ea = np.zeros((3, N, N, N))
            ea[a] = 1.0
            res_ea = vector_laplacian(grid, geom, ea)
            for c in range(3):
                G3[c, a] = float(np.mean(np.einsum("i...,i...->...", geom["g"][c], res_ea)))
        G3 = 0.5 * (G3 + G3.T)
        has_invertible_G3 = (np.linalg.cond(G3) < 1e10) and (np.min(np.abs(np.linalg.eigvalsh(G3))) > 1e-12)
        G3_inv = np.linalg.inv(G3) if has_invertible_G3 else None
    else:
        has_invertible_G3 = False
        G3_inv = None

    def matvec(v):
        W = v.reshape(3, N, N, N)
        out = vector_laplacian(grid, geom, W)
        if reg != 0.0:
            out = out - reg * W
        return out.reshape(size)

    def precond(v):
        R = v.reshape(3, N, N, N)
        P = grid.inv_flat_delta_L(R)
        if has_invertible_G3:
            rm = np.array([float(np.mean(np.einsum("i...,i...->...", geom["g"][a], R))) for a in range(3)])
            cm = G3_inv @ rm
            P += cm[:, None, None, None]
        elif reg != 0.0:
            rm = np.mean(R, axis=(1, 2, 3))
            P -= (rm / reg)[:, None, None, None]
        return P.reshape(size)

    Aop = LinearOperator((size, size), matvec=matvec, dtype=float)
    Mop = LinearOperator((size, size), matvec=precond, dtype=float)
    sol, info = gmres(Aop, b, M=Mop, rtol=tol, atol=1e-14, restart=60, maxiter=maxiter)
    W = sol.reshape(3, N, N, N)
    resid = np.max(np.abs(vector_laplacian(grid, geom, W) - (reg * W if reg != 0 else 0.0) - rhs))
    return W, info, float(resid)


def project_tt_tensor(grid: SpectralTorus3D, geom: dict, M: np.ndarray, tol=1e-12):
    """
    Covariant York TT projection on (T^3, g):
      M_TF^{ij} = M^{ij} - (1/3) g^{ij} g_{kl} M^{kl}
      Solve (Delta_L U)^i = -D_j M_TF^{ij}
      A_TT^{ij} = M_TF^{ij} + (L U)^{ij}.
    """
    g = geom["g"]
    ginv = geom["ginv"]
    Msym = 0.5 * (M + np.swapaxes(M, 0, 1))
    trM = np.einsum("ij...,ij...->...", g, Msym)
    MTF = Msym - (trM / 3.0)[None, None] * ginv
    rhs = -div_sym_tensor_up(grid, geom, MTF)
    U, info, lin_res = solve_vector_laplacian(grid, geom, rhs, tol=tol)
    A_TT = MTF + conformal_killing_op(grid, geom, U)
    A_TT = 0.5 * (A_TT + np.swapaxes(A_TT, 0, 1))
    tr_err = float(np.max(np.abs(np.einsum("ij...,ij...->...", g, A_TT))))
    div_err = float(np.max(np.abs(div_sym_tensor_up(grid, geom, A_TT))))
    return A_TT, {"info": int(info), "lin_res": lin_res, "tr_err": tr_err, "div_err": div_err}


def contract_A2(geom: dict, A_up: np.ndarray):
    """Compute A_{ij} A^{ij} with respect to conformal metric g."""
    g = geom["g"]
    return np.einsum("ia...,jb...,ij...,ab...->...", g, g, A_up, A_up)


def compute_physical_constraints_spectral(grid: SpectralTorus3D, geom_bar: dict,
                                          psi: np.ndarray, K: np.ndarray,
                                          A_bar_up: np.ndarray,
                                          dphi: np.ndarray, Pi: np.ndarray,
                                          V_phi: np.ndarray):
    """
    Reconstruct physical (gamma_ij, K_ij, rho, S_i) and evaluate ADM constraints
    H = R + K^2 - K_ij K^ij - 16*pi*rho and M^i = D_j (K^{ij} - gamma^{ij} K) - 8*pi*S^i
    directly on the physical 3-metric gamma_ij = psi^4 gamma_bar_ij!
    """
    gamma = (psi ** 4)[None, None] * geom_bar["g"]
    gphys = build_metric_geometry(grid, gamma)
    ginv = gphys["ginv"]

    # Physical K_{ij} = psi^(-2) A_bar_{ij} + (1/3) K gamma_{ij}
    A_bar_dn = np.einsum("ia...,jb...,ab...->ij...", geom_bar["g"], geom_bar["g"], A_bar_up)
    K_dn = (psi ** (-2))[None, None] * A_bar_dn + (K / 3.0)[None, None] * gamma
    K_up = np.einsum("ia...,jb...,ab...->ij...", ginv, ginv, K_dn)
    K_tr = np.einsum("ij...,ij...->...", ginv, K_dn)
    K2_contr = np.einsum("ij...,ij...->...", K_dn, K_up)

    # Matter sources
    gradphi2 = np.einsum("ij...,i...,j...->...", ginv, dphi, dphi)
    rho = 0.5 * gradphi2 + 0.5 * Pi ** 2 + V_phi
    S_dn = -Pi[None] * dphi
    S_up = np.einsum("ij...,j...->i...", ginv, S_dn)

    # Hamiltonian constraint
    H = gphys["R"] + K_tr ** 2 - K2_contr - 16.0 * np.pi * rho
    H_scale = float(np.max(np.abs(gphys["R"]) + K_tr ** 2 + K2_contr + np.abs(16.0 * np.pi * rho)))

    # Momentum constraint M^i = D_j(K^{ij} - ginv^{ij} K) - 8*pi*S^i
    T_up = K_up - K_tr[None, None] * ginv
    divT = div_sym_tensor_up(grid, gphys, T_up)
    M_up = divT - 8.0 * np.pi * S_up
    # Also compute physical norm sqrt(gamma_ij M^i M^j) and scale
    M_norm = np.sqrt(np.maximum(np.einsum("ij...,i...,j...->...", gamma, M_up, M_up), 0.0))
    divT_norm = np.sqrt(np.maximum(np.einsum("ij...,i...,j...->...", gamma, divT, divT), 0.0))
    S_norm = np.sqrt(np.maximum(np.einsum("ij...,i...,j...->...", gamma, S_up, S_up), 0.0))
    M_scale = float(np.max(divT_norm + 8.0 * np.pi * S_norm))

    return {
        "gamma": gamma,
        "K_dn": K_dn,
        "K_up": K_up,
        "K_tr": K_tr,
        "rho": rho,
        "S_dn": S_dn,
        "S_up": S_up,
        "R_phys": gphys["R"],
        "H": H,
        "M_up": M_up,
        "H_max": float(np.max(np.abs(H))),
        "H_l2": float(np.sqrt(np.mean(H ** 2))),
        "H_rel": float(np.max(np.abs(H)) / max(H_scale, 1e-30)),
        "M_max": float(np.max(M_norm)),
        "M_l2": float(np.sqrt(np.mean(M_norm ** 2))),
        "M_rel": float(np.max(M_norm) / max(M_scale, 1e-30)),
        "H_scale": H_scale,
        "M_scale": M_scale,
        "gphys": gphys,
    }


def compute_constraints_fd4(L: float, gamma: np.ndarray, K_dn: np.ndarray,
                            dphi: np.ndarray, Pi: np.ndarray, V_phi: np.ndarray):
    """
    Completely independent 4th-order centered finite-difference evaluator of the
    physical ADM Hamiltonian and momentum constraints (NO FFTs used anywhere!).
    """
    N = gamma.shape[-1]
    dx = L / N

    def fd1(f, axis):
        return (
            -np.roll(f, -2, axis=axis)
            + 8.0 * np.roll(f, -1, axis=axis)
            - 8.0 * np.roll(f, 1, axis=axis)
            + np.roll(f, 2, axis=axis)
        ) / (12.0 * dx)

    gm = np.moveaxis(gamma, (0, 1), (-2, -1))
    ginv = np.moveaxis(np.linalg.inv(gm), (-2, -1), (0, 1))

    dg = np.empty((3, 3, 3, N, N, N))
    for i in range(3):
        for j in range(3):
            for a in range(3):
                dg[a, i, j] = fd1(gamma[i, j], a)
    bracket = (
        np.transpose(dg, (1, 2, 0, 3, 4, 5))
        + np.transpose(dg, (1, 0, 2, 3, 4, 5))
        - dg
    )
    Gamma = 0.5 * np.einsum("kl...,lij...->kij...", ginv, bracket)
    trG = np.einsum("kik...->i...", Gamma)
    Ric = np.zeros((3, 3, N, N, N))
    for i in range(3):
        for j in range(3):
            val = np.zeros((N, N, N))
            for k in range(3):
                val += fd1(Gamma[k, i, j], k)
            val -= fd1(trG[i], j)
            Ric[i, j] = val
    Ric += np.einsum("l...,lij...->ij...", trG, Gamma) - np.einsum("kjl...,lik...->ij...", Gamma, Gamma)
    Ric = 0.5 * (Ric + np.swapaxes(Ric, 0, 1))
    R = np.einsum("ij...,ij...->...", ginv, Ric)

    K_up = np.einsum("ia...,jb...,ab...->ij...", ginv, ginv, K_dn)
    K_tr = np.einsum("ij...,ij...->...", ginv, K_dn)
    K2_contr = np.einsum("ij...,ij...->...", K_dn, K_up)
    rho = 0.5 * np.einsum("ij...,i...,j...->...", ginv, dphi, dphi) + 0.5 * Pi ** 2 + V_phi
    S_up = np.einsum("ij...,j...->i...", ginv, -Pi[None] * dphi)

    H = R + K_tr ** 2 - K2_contr - 16.0 * np.pi * rho
    T_up = K_up - K_tr[None, None] * ginv
    divT = np.zeros((3, N, N, N))
    for i in range(3):
        for j in range(3):
            divT[i] += fd1(T_up[i, j], j)
    divT += np.einsum("ijk...,kj...->i...", Gamma, T_up) + np.einsum("k...,ik...->i...", trG, T_up)
    M_up = divT - 8.0 * np.pi * S_up
    M_norm = np.sqrt(np.maximum(np.einsum("ij...,i...,j...->...", gamma, M_up, M_up), 0.0))
    return {
        "H_max": float(np.max(np.abs(H))),
        "H_l2": float(np.sqrt(np.mean(H ** 2))),
        "M_max": float(np.max(M_norm)),
        "M_l2": float(np.sqrt(np.mean(M_norm ** 2))),
    }


def compute_weyl_invariants(grid: SpectralTorus3D, phys: dict, dphi: np.ndarray):
    """
    Compute electric E_ij and magnetic B_ij parts of the 4D Weyl tensor on the Cauchy slice:
      E_{ij} = (R_{ij} + K K_{ij} - K_{ik} K^k{}_j - 8*pi S_{ij})^TF  (for vacuum/scalar: T_ij^TF = (d_i phi d_j phi)^TF!)
      B_{ij} = eps_i{}^{kl} D_k K_{jl} (symmetrized, using eps_{ijk} = sqrt(gamma) [ijk]).
      C = C_{abcd} C^{abcd} = 8 (E_{ij} E^{ij} - B_{ij} B^{ij})
      P = C_{abcd} *C^{abcd} = 16 E_{ij} B^{ij}  (up to orientation sign).
    """
    gphys = phys["gphys"]
    gamma = gphys["g"]
    ginv = gphys["ginv"]
    Gamma = gphys["Gamma"]
    sqrtg = gphys["sqrtg"]
    K_dn = phys["K_dn"]
    K_tr = phys["K_tr"]
    KK = np.einsum("ik...,kl...,lj...->ij...", K_dn, ginv, K_dn)
    S_tf = np.einsum("i...,j...->ij...", dphi, dphi)
    tr_Stf = np.einsum("ij...,ij...->...", ginv, S_tf)
    S_tf = S_tf - (tr_Stf / 3.0)[None, None] * gamma
    E_raw = gphys["Ric"] + K_tr[None, None] * K_dn - KK - 4.0 * np.pi * S_tf
    trE = np.einsum("ij...,ij...->...", ginv, E_raw)
    E = 0.5 * (E_raw + np.swapaxes(E_raw, 0, 1)) - (trE / 3.0)[None, None] * gamma

    # D_k K_{jl}
    N = grid.N
    dK = np.empty((3, 3, 3, N, N, N))
    for j in range(3):
        for l in range(j, 3):
            gr = grid.grad(K_dn[j, l])
            dK[:, j, l] = gr
            dK[:, l, j] = gr
    DK = dK - np.einsum("mkj...,ml...->kjl...", Gamma, K_dn) - np.einsum("mkl...,jm...->kjl...", Gamma, K_dn)

    # Levi-Civita eps_i^{kl} = gamma_{ia} * (1/sqrt(g)) * [akl]
    lc = np.zeros((3, 3, 3))
    lc[0, 1, 2] = lc[1, 2, 0] = lc[2, 0, 1] = 1.0
    lc[0, 2, 1] = lc[2, 1, 0] = lc[1, 0, 2] = -1.0
    eps_i_kl = np.einsum("ia...,akl->ikl...", gamma, lc) / sqrtg[None, None, None]
    B_raw = np.einsum("ikl...,kjl...->ij...", eps_i_kl, DK)
    B = 0.5 * (B_raw + np.swapaxes(B_raw, 0, 1))
    trB = np.einsum("ij...,ij...->...", ginv, B)
    B = B - (trB / 3.0)[None, None] * gamma

    E2 = np.einsum("ia...,jb...,ij...,ab...->...", ginv, ginv, E, E)
    B2 = np.einsum("ia...,jb...,ij...,ab...->...", ginv, ginv, B, B)
    EB = np.einsum("ia...,jb...,ij...,ab...->...", ginv, ginv, E, B)
    C_weyl = 8.0 * (E2 - B2)
    P_cp = 16.0 * EB
    return {
        "E2_max": float(np.max(E2)),
        "E2_rms": float(np.sqrt(np.mean(E2 ** 2))),
        "B2_max": float(np.max(B2)),
        "B2_rms": float(np.sqrt(np.mean(B2 ** 2))),
        "C_rms": float(np.sqrt(np.mean(C_weyl ** 2))),
        "P_rms": float(np.sqrt(np.mean(P_cp ** 2))),
    }


def solve_noncf_ctt(grid: SpectralTorus3D, geom_bar: dict, A_TT_up: np.ndarray,
                    dphi: np.ndarray, Pi: np.ndarray, V_phi: np.ndarray,
                    K: np.ndarray, psi_init=None, W_init=None,
                    tol=1e-11, max_newton=25, gmres_tol=1e-7):
    """
    Solve the full coupled non-CF CTT constraint system for (psi, W^i) given fixed K:
      H = 8 D^2 psi - psi (R_bar - 8*pi |dphi|^2_bar) - psi^5 ((2/3) K^2 - 16*pi rho0) + psi^(-7) |A|^2 = 0
      M = (Delta_L W)^i - (2/3) psi^6 ginv^{ij} d_j K - 8*pi psi^6 ginv^{ij} S_j = 0
    using matrix-free Newton-GMRES with block-diagonal flat Fourier preconditioner.
    """
    N = grid.N
    n3 = N ** 3
    ginv = geom_bar["ginv"]
    R_bar = geom_bar["R"]
    gradphi2_bar = np.einsum("ij...,i...,j...->...", ginv, dphi, dphi)
    rho0 = 0.5 * Pi ** 2 + V_phi
    S_dn = -Pi[None] * dphi
    S_up_bar = np.einsum("ij...,j...->i...", ginv, S_dn)
    dK_up_bar = np.einsum("ij...,j...->i...", ginv, grid.grad(K))
    coeff_1 = R_bar - 8.0 * np.pi * gradphi2_bar
    coeff_5 = (2.0 / 3.0) * K ** 2 - 16.0 * np.pi * rho0

    psi = np.ones((N, N, N)) if psi_init is None else psi_init.copy()
    W = np.zeros((3, N, N, N)) if W_init is None else W_init.copy()

    # Precompute 3x3 constant-mode Galerkin inverse for Delta_L preconditioner
    G3 = np.zeros((3, 3))
    for a in range(3):
        ea = np.zeros((3, N, N, N))
        ea[a] = 1.0
        rea = vector_laplacian(grid, geom_bar, ea)
        for c in range(3):
            G3[c, a] = float(np.mean(np.einsum("i...,i...->...", geom_bar["g"][c], rea)))
    G3 = 0.5 * (G3 + G3.T)
    has_G3 = (np.linalg.cond(G3) < 1e10) and (np.min(np.abs(np.linalg.eigvalsh(G3))) > 1e-12)
    G3_inv = np.linalg.inv(G3) if has_G3 else None

    def eval_res(psi_, W_):
        LW = conformal_killing_op(grid, geom_bar, W_)
        A = A_TT_up + LW
        A2 = contract_A2(geom_bar, A)
        H = 8.0 * cov_laplacian(grid, geom_bar, psi_) - psi_ * coeff_1 - (psi_ ** 5) * coeff_5 + (psi_ ** (-7)) * A2
        M = div_sym_tensor_up(grid, geom_bar, LW) - (psi_ ** 6)[None] * ((2.0 / 3.0) * dK_up_bar + 8.0 * np.pi * S_up_bar)
        return np.concatenate([H.reshape(n3), M.reshape(3 * n3)]), A, A2

    def solve_step(psi_, W_, A_, A2_, res_vec):
        # J = [[dH/dpsi, dH/dW], [dM/dpsi, Delta_L]]
        # dH/dpsi * u = 8 D^2 u - (coeff_1 + 5 psi^4 coeff_5 + 7 psi^(-8) A2) u
        q = coeff_1 + 5.0 * (psi_ ** 4) * coeff_5 + 7.0 * (psi_ ** (-8)) * A2_
        q_mean = float(np.mean(q))
        c_prec = q_mean if abs(q_mean) > 1e-6 else 1.0
        A_dn = np.einsum("ia...,jb...,ab...->ij...", geom_bar["g"], geom_bar["g"], A_)
        src_M = (2.0 / 3.0) * dK_up_bar + 8.0 * np.pi * S_up_bar

        def jvp(v):
            u = v[:n3].reshape(N, N, N)
            dW = v[n3:].reshape(3, N, N, N)
            LdW = conformal_killing_op(grid, geom_bar, dW)
            dA2 = 2.0 * np.einsum("ij...,ij...->...", A_dn, LdW)
            jH = 8.0 * cov_laplacian(grid, geom_bar, u) - q * u + (psi_ ** (-7)) * dA2
            jM = div_sym_tensor_up(grid, geom_bar, LdW) - (6.0 * (psi_ ** 5) * u)[None] * src_M
            return np.concatenate([jH.reshape(n3), jM.reshape(3 * n3)])

        def prec(v):
            rH = v[:n3].reshape(N, N, N)
            rM = v[n3:].reshape(3, N, N, N)
            pH = grid.inv_flat_helmholtz(rH, c=c_prec)
            pM = grid.inv_flat_delta_L(rM)
            if has_G3:
                rm = np.array([float(np.mean(np.einsum("i...,i...->...", geom_bar["g"][a], rM))) for a in range(3)])
                cm = G3_inv @ rm
                pM += cm[:, None, None, None]
            return np.concatenate([pH.reshape(n3), pM.reshape(3 * n3)])

        size = 4 * n3
        Jop = LinearOperator((size, size), matvec=jvp, dtype=float)
        Mop = LinearOperator((size, size), matvec=prec, dtype=float)
        dv, info = gmres(Jop, -res_vec, M=Mop, rtol=gmres_tol, atol=1e-14, restart=60, maxiter=300)
        return dv[:n3].reshape(N, N, N), dv[n3:].reshape(3, N, N, N), info

    history = []
    for it in range(max_newton):
        res, A, A2 = eval_res(psi, W)
        rmax = float(np.max(np.abs(res)))
        rl2 = float(np.sqrt(np.mean(res ** 2)))
        history.append({"iter": it, "max_res": rmax, "l2_res": rl2})
        if rmax < tol:
            break
        dpsi, dW, info = solve_step(psi, W, A, A2, res)
        alpha = 1.0
        rnorm = float(np.linalg.norm(res))
        accepted = False
        while alpha >= 1e-4:
            psit = psi + alpha * dpsi
            if np.min(psit) > 0.05:
                Wt = W + alpha * dW
                rt, _, _ = eval_res(psit, Wt)
                if float(np.linalg.norm(rt)) < rnorm * (1.0 - 1e-4 * alpha) or float(np.linalg.norm(rt)) < tol:
                    psi, W = psit, Wt
                    accepted = True
                    break
            alpha *= 0.5
        if not accepted:
            break

    res, A, A2 = eval_res(psi, W)
    return {
        "psi": psi,
        "W": W,
        "K": K,
        "A_bar_up": A,
        "max_res": float(np.max(np.abs(res))),
        "iters": len(history) - 1,
        "history": history,
    }


def solve_noncf_cttk(grid: SpectralTorus3D, geom_bar: dict, A_TT_up: np.ndarray,
                     dphi: np.ndarray, Pi: np.ndarray, V_phi: np.ndarray,
                     psi: np.ndarray, W_init=None, sign_K=-1.0,
                     tol=1e-11, max_newton=30, gmres_tol=1e-8):
    """
    Solve the coupled non-CF CTTK system for (K, W^i) given fixed psi > 0:
      K = sign_K * sqrt(12 psi^-5 D^2 psi - (3/2) psi^-4 R_bar + (3/2) psi^-12 |A|^2 + 24*pi*rho)
      M = (Delta_L W)^i - (2/3) psi^6 ginv^{ij} d_j K - 8*pi psi^6 ginv^{ij} S_j = 0.
    """
    N = grid.N
    size = 3 * N ** 3
    ginv = geom_bar["ginv"]
    R_bar = geom_bar["R"]
    lap_psi = cov_laplacian(grid, geom_bar, psi)
    gradphi2_bar = np.einsum("ij...,i...,j...->...", ginv, dphi, dphi)
    rho = 0.5 * (psi ** (-4)) * gradphi2_bar + 0.5 * Pi ** 2 + V_phi
    S_dn = -Pi[None] * dphi
    S_up_bar = np.einsum("ij...,j...->i...", ginv, S_dn)
    base_K2 = 12.0 * (psi ** (-5)) * lap_psi - 1.5 * (psi ** (-4)) * R_bar + 24.0 * np.pi * rho

    G3 = np.zeros((3, 3))
    for a in range(3):
        ea = np.zeros((3, N, N, N))
        ea[a] = 1.0
        rea = vector_laplacian(grid, geom_bar, ea)
        for c in range(3):
            G3[c, a] = float(np.mean(np.einsum("i...,i...->...", geom_bar["g"][c], rea)))
    G3 = 0.5 * (G3 + G3.T)
    has_G3 = (np.linalg.cond(G3) < 1e10) and (np.min(np.abs(np.linalg.eigvalsh(G3))) > 1e-12)
    G3_inv = np.linalg.inv(G3) if has_G3 else None

    W = np.zeros((3, N, N, N)) if W_init is None else W_init.copy()

    def eval_res(W_):
        LW = conformal_killing_op(grid, geom_bar, W_)
        A = A_TT_up + LW
        A2 = contract_A2(geom_bar, A)
        K2 = base_K2 + 1.5 * (psi ** (-12)) * A2
        if np.any(K2 <= 0.0):
            return None, None, None, None
        K = sign_K * np.sqrt(K2)
        dK_up = np.einsum("ij...,j...->i...", ginv, grid.grad(K))
        M = div_sym_tensor_up(grid, geom_bar, LW) - (psi ** 6)[None] * ((2.0 / 3.0) * dK_up + 8.0 * np.pi * S_up_bar)
        return M, K, A, A2

    history = []
    for it in range(max_newton):
        M, K, A, A2 = eval_res(W)
        if M is None:
            raise RuntimeError("K^2 became non-positive during CTTK iteration.")
        rmax = float(np.max(np.abs(M)))
        history.append({"iter": it, "max_res": rmax, "l2_res": float(np.sqrt(np.mean(M ** 2)))})
        if rmax < tol:
            break
        A_dn = np.einsum("ia...,jb...,ab...->ij...", geom_bar["g"], geom_bar["g"], A)

        def jvp(v):
            dW = v.reshape(3, N, N, N)
            LdW = conformal_killing_op(grid, geom_bar, dW)
            dA2 = 2.0 * np.einsum("ij...,ij...->...", A_dn, LdW)
            # K^2 = base + 1.5 psi^-12 A2 => 2 K dK = 1.5 psi^-12 dA2 => dK = 0.75 psi^-12 dA2 / K
            dK = 0.75 * (psi ** (-12)) * dA2 / K
            ddK_up = np.einsum("ij...,j...->i...", ginv, grid.grad(dK))
            jM = div_sym_tensor_up(grid, geom_bar, LdW) - (2.0 / 3.0) * (psi ** 6)[None] * ddK_up
            return jM.reshape(size)

        def prec(v):
            rM = v.reshape(3, N, N, N)
            pM = grid.inv_flat_delta_L(rM)
            if has_G3:
                rm = np.array([float(np.mean(np.einsum("i...,i...->...", geom_bar["g"][a], rM))) for a in range(3)])
                cm = G3_inv @ rm
                pM += cm[:, None, None, None]
            return pM.reshape(size)

        Jop = LinearOperator((size, size), matvec=jvp, dtype=float)
        Mop = LinearOperator((size, size), matvec=prec, dtype=float)
        dv, info = gmres(Jop, -M.reshape(size), M=Mop, rtol=gmres_tol, atol=1e-14, restart=60, maxiter=300)
        dW = dv.reshape(3, N, N, N)
        alpha = 1.0
        rnorm = float(np.linalg.norm(M))
        accepted = False
        while alpha >= 1e-4:
            Wt = W + alpha * dW
            Mt, _, _, _ = eval_res(Wt)
            if Mt is not None and (float(np.linalg.norm(Mt)) < rnorm * (1.0 - 1e-4 * alpha) or float(np.max(np.abs(Mt))) < tol):
                W = Wt
                accepted = True
                break
            alpha *= 0.5
        if not accepted:
            break

    M, K, A, A2 = eval_res(W)
    return {
        "psi": psi,
        "W": W,
        "K": K,
        "A_bar_up": A,
        "max_res": float(np.max(np.abs(M))),
        "iters": len(history) - 1,
        "history": history,
    }


def upsample_3d(f: np.ndarray, N_new: int):
    """Fourier zero-padding upsample of a real 3D periodic array (..., N, N, N) -> (..., N_new, N_new, N_new).
    Works cleanly for both odd and even N_old (odd N recommended to avoid Nyquist splitting)."""
    N_old = f.shape[-1]
    if N_new == N_old:
        return f.copy()
    fh = np.fft.fftn(f, axes=(-3, -2, -1))
    out_shape = f.shape[:-3] + (N_new, N_new, N_new)
    fh_new = np.zeros(out_shape, dtype=complex)
    if N_old % 2 == 1:
        h = (N_old + 1) // 2
        idx_old = [slice(0, h), slice(-(h - 1), None)]
    else:
        h = N_old // 2
        idx_old = [slice(0, h), slice(-h + 1, None)]
    for sx in idx_old:
        for sy in idx_old:
            for sz in idx_old:
                fh_new[(..., sx, sy, sz)] = fh[(..., sx, sy, sz)]
    return np.fft.ifftn(fh_new, axes=(-3, -2, -1)).real * (N_new / N_old) ** 3
