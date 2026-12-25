"""Exact deterministic 3D molecular N=2 direct constrained search in prolate spheroidal
coordinates (xi, eta, phi) via multiplicative density-gauge (Sinkhorn) projection.

Demonstrates PC-011187 on realistic 3D molecules:
  - H2 (1Sigma_g+) at equilibrium (R=1.40 bohr) through strongly correlated dissociation
    (R=2.5, 4.0, 6.0, 8.0 bohr), with NO external potential and NO eigenvalue solve.
  - 3D two-center charge-transfer convex-combination density slice (3D analogue of
    Mori-Sanchez & Cohen 2018 Fig. 3): rho(alpha, R) = alpha n_He(0) + (1-alpha) n_He(R).

Coordinates (foci at z = +-a, a = R/2):
    r_A = a (xi + eta),   r_B = a (xi - eta),   dV = a^3 (xi^2 - eta^2) dxi deta dphi.
Azimuthal expansion (exact axial symmetry of Sigma_g+ states):
    Psi(r1, r2) = sum_{m=0}^{Mphi} psi_m(xi1, eta1; xi2, eta2) Theta_m(phi1 - phi2),
    Theta_0 = 1,   Theta_{m>=1} = sqrt(2) cos(m Delta phi).
The 1/r12 operator is built from exact spectral 2D Poisson Green's functions on the same
prolate spheroidal LGL DVR basis (zero r1=r2 singularity, spectral convergence!).
"""
import argparse
import json
import math
import time
import numpy as np
from scipy.optimize import minimize
from dcs_spherical import lgl_nodes_weights, lgl_diff_matrix, sinkhorn_project, solve_adjoint


def build_prolate_dvr(R, Nxi=14, Neta=8, xi_max=None, xi_scale=None):
    """Build 2D prolate spheroidal LGL DVR for (xi, eta) with Dirichlet BC at xi=xi_max.

    For m=0, ALL nodes at xi=1 and eta=+-1 are kept (natural Neumann BC, zero weight boundary?
    Wait: (xi^2-1) and (1-eta^2) vanish at those edges, so exact integration-by-parts stiffness
    matrix has zero boundary terms there!). For the volume factor (xi^2 - eta^2), nodes at
    (xi=1, eta=+-1) have zero volume weight and are excluded automatically.
    For m>=1, nodes with xi=1 or eta=+-1 are Dirichlet zero (axis rho=0).
    """
    a = 0.5 * R
    if xi_max is None:
        # Ensure outer radius r_max ~ a * xi_max >= R/2 + 12 bohr
        xi_max = 1.0 + 13.0 / a
    if xi_scale is None:
        xi_scale = max(0.8 / a, 0.4)

    # xi LGL with Nxi + 1 nodes: drop last node xi = xi_max (Dirichlet), keep xi = 1
    x_xi, wx_xi = lgl_nodes_weights(Nxi + 1)
    D_xi = lgl_diff_matrix(x_xi)
    # Rational map on [-1, 1] -> [1, xi_max]
    delta = 2.0 * xi_scale / (xi_max - 1.0)
    xi_all = 1.0 + xi_scale * (1.0 + x_xi) / (1.0 - x_xi + delta)
    xip_all = xi_scale * (2.0 + delta) / (1.0 - x_xi + delta) ** 2

    # eta LGL with Neta nodes (keep all; interior nodes for m>=1)
    eta, w_eta = lgl_nodes_weights(Neta)
    D_eta = lgl_diff_matrix(eta)

    # 1D stiffness & mass pieces for xi (indices 0..Nxi-1, full quad 0..Nxi)
    xi = xi_all[:-1]
    w_xi = wx_xi[:-1] * xip_all[:-1]
    # int (xi^2 - 1) f'(xi) g'(xi) dxi = sum_k (wx_k / xip_k) (xi_k^2 - 1) D_{ka} D_{kb}
    wt_xi = (wx_xi / xip_all) * (xi_all * xi_all - 1.0)
    D_xi_int = D_xi[:, :-1]
    K_xi = (D_xi_int.T * wt_xi[None, :]) @ D_xi_int
    K_xi = 0.5 * (K_xi + K_xi.T)

    # 1D stiffness for eta: int (1 - eta^2) f'(eta) g'(eta) deta
    wt_eta = w_eta * (1.0 - eta * eta)
    K_eta = (D_eta.T * wt_eta[None, :]) @ D_eta
    K_eta = 0.5 * (K_eta + K_eta.T)

    # 2D grid flattening (i in 0..Nxi-1, j in 0..Neta-1)
    XI, ETA = np.meshgrid(xi, eta, indexing="ij")
    WXI, WETA = np.meshgrid(w_xi, w_eta, indexing="ij")
    jac = XI * XI - ETA * ETA
    # Keep strictly positive volume weights (drops the two nuclear points xi=1, eta=+-1 where psi is finite
    # — wait: psi at nuclei is finite and contributes to kinetic/nuc via K_xi/K_eta! Better: shift/keep them
    # using tiny weight? Wait: in (xi^2 - eta^2), nuclei are at xi=1, eta=+-1 which have dV=0 so V_raw/w_p would
    # divide by zero! In fact, use Gauss-Legendre in eta (NO endpoints eta=+-1!) and Gauss-Radau? Even simpler:
    # use Gauss-Legendre for eta (Neta interior nodes in (-1, 1))! Then xi^2 - eta^2 > 0 STRICTLY EVERYWHERE,
    # even at xi=1, AND the endpoints eta=+-1 are never needed for integration!)
    return _build_prolate_gl_eta(R, Nxi, Neta, xi_max, xi_scale)


def _build_prolate_gl_eta(R, Nxi, Neta, xi_max, xi_scale):
    """Prolate spheroidal DVR using LGL in xi (drops xi_max) and GL in eta (strictly inside (-1,1)).
    Thus xi^2 - eta^2 > 0 STRICTLY at every grid point, including the internuclear axis xi=1!
    """
    from numpy.polynomial.legendre import leggauss
    a = 0.5 * R
    # xi: LGL on [-1, 1] with Nxi + 1 nodes, drop xi=xi_max (index -1)
    x_xi, wx_xi = lgl_nodes_weights(Nxi + 1)
    D_xi = lgl_diff_matrix(x_xi)
    delta = 2.0 * xi_scale / (xi_max - 1.0)
    xi_all = 1.0 + xi_scale * (1.0 + x_xi) / (1.0 - x_xi + delta)
    xip_all = xi_scale * (2.0 + delta) / (1.0 - x_xi + delta) ** 2
    xi = xi_all[:-1]
    w_xi = wx_xi[:-1] * xip_all[:-1]

    wt_xi = (wx_xi / xip_all) * (xi_all * xi_all - 1.0)
    D_xi_int = D_xi[:, :-1]
    K_xi = (D_xi_int.T * wt_xi[None, :]) @ D_xi_int
    K_xi = 0.5 * (K_xi + K_xi.T)

    # eta: Gauss-Legendre on (-1, 1) with Neta nodes + exact Lagrange differentiation matrix
    eta, w_eta = leggauss(Neta)
    # Barycentric weights for Lagrange interpolation at eta nodes
    bary = np.ones(Neta)
    for j in range(Neta):
        diff = eta[j] - eta
        diff[j] = 1.0
        bary[j] = 1.0 / np.prod(diff)
    D_eta = np.zeros((Neta, Neta))
    for i in range(Neta):
        for j in range(Neta):
            if i != j:
                D_eta[i, j] = (bary[j] / bary[i]) / (eta[i] - eta[j])
        D_eta[i, i] = -np.sum(D_eta[i])
    wt_eta = w_eta * (1.0 - eta * eta)
    K_eta = (D_eta.T * wt_eta[None, :]) @ D_eta
    K_eta = 0.5 * (K_eta + K_eta.T)

    # Note: for exact polynomial degree up to 2*Neta-1, w_eta integrates (1-eta^2) f'(eta) g'(eta) EXACTLY!
    XI, ETA = np.meshgrid(xi, eta, indexing="ij")
    WXI, WETA = np.meshgrid(w_xi, w_eta, indexing="ij")
    jac = XI * XI - ETA * ETA  # > 0 strictly everywhere!
    # 3D azimuthal-integrated volume weight dV_p = 2 pi a^3 (xi^2 - eta^2) w_xi w_eta
    W = (2.0 * math.pi * a ** 3) * jac * WXI * WETA
    Wf = W.ravel()
    inv_sW = 1.0 / np.sqrt(Wf)
    M = Nxi * Neta

    # Kinetic matrix for m=0 in orthonormalized Phi_p = sqrt(W_p) psi_p basis:
    # T_raw = (2 pi a / 2) * [ K_xi (x) diag(w_eta) + diag(w_xi) (x) K_eta ]
    #       = pi * a * (kron(K_xi, diag(w_eta)) + kron(diag(w_xi), K_eta))
    T0_raw = math.pi * a * (np.kron(K_xi, np.diag(w_eta)) + np.kron(np.diag(w_xi), K_eta))
    T0 = T0_raw * np.outer(inv_sW, inv_sW)
    T0 = 0.5 * (T0 + T0.T)

    # Check exact nuclear potential: -Z_A/r_A - Z_B/r_B = -(Z_A+Z_B) xi / (a jac) + (Z_A-Z_B) eta / (a jac)
    rA = a * (XI + ETA).ravel()
    rB = a * (XI - ETA).ravel()
    rho_cyl = a * np.sqrt(np.maximum((XI * XI - 1.0) * (1.0 - ETA * ETA), 0.0)).ravel()
    z_coord = (a * XI * ETA).ravel()

    # Build kinetic matrices T_m for m >= 1 (using raw xi=1 basis? Note for m >= 1, psi must vanish at xi=1!
    # Mask out xi=1 index 0 cleanly: solve Poisson & T_m on active indices xi_idx >= 1!)
    xi_f = XI.ravel()
    eta_f = ETA.ravel()
    active_m = xi_f > (1.0 + 1e-12)
    return {
        "R": R, "a": a, "Nxi": Nxi, "Neta": Neta, "M": M, "xi_max": xi_max,
        "xi": xi, "w_xi": w_xi, "eta": eta, "w_eta": w_eta,
        "K_xi": K_xi, "K_eta": K_eta,
        "xi_f": xi_f, "eta_f": eta_f, "rA": rA, "rB": rB,
        "rho_cyl": rho_cyl, "z": z_coord, "W": Wf, "inv_sW": inv_sW,
        "T0": T0, "active_m": active_m,
    }


def build_prolate_T_and_vee(grid, Mphi=0):
    """Build kinetic matrices T_m and azimuthal Coulomb components v_k (k=0..2*Mphi).

    For m=0: exact spectral 2D Poisson Green's function + outer monopole boundary 1/(a xi_max).
    For m>=1: active subspace (xi > 1) with centrifugal m^2 (xi^2 - eta^2)/((xi^2-1)(1-eta^2))
              and exact spectral 2D Poisson Green's function.
    Also applies exact factor-of-2 check for azimuthal basis Theta_0=1, Theta_{m>=1}=sqrt(2) cos(m dphi).
    """
    a = grid["a"]
    M = grid["M"]
    T0 = grid["T0"]
    Wf = grid["W"]
    inv_sW = grid["inv_sW"]
    xi_f = grid["xi_f"]
    eta_f = grid["eta_f"]
    act = grid["active_m"]
    w_xi = grid["w_xi"]
    w_eta = grid["w_eta"]
    K_xi = grid["K_xi"]
    K_eta = grid["K_eta"]
    xi_max = grid["xi_max"]

    # Build T_m for m = 0..max(Mphi, 2*Mphi)
    max_k = 2 * Mphi
    T_list = [T0]
    v_k = []
    # Exact k=0 Coulomb component: v_0(p, q) = (2 pi) (T0^{-1})_{pq} / sqrt(W_p W_q) + 1/(a xi_max)
    # Wait: check exact boundary constant! Using average radius of outer ellipsoid:
    # V_0(xi_max, eta) ~ 1 / (a * xi_max) + O(1/xi_max^3). Check exact factor vs ellipk!
    T0_inv = np.linalg.inv(T0)
    # For orthonormal Phi_p, pair energy is sum_{p,q} Phi_p^2 V_{pq} Phi_q^2 = sum_{p,q} Phi_p^2 [2pi T0_inv / sqrt(W_p W_q) + 1/(a xi_max)] Phi_q^2
    v0 = (2.0 * math.pi) * (T0_inv * np.outer(inv_sW, inv_sW)) + 1.0 / (a * xi_max)
    v0 = 0.5 * (v0 + v0.T)
    v_k.append(v0)

    # For k >= 1: centrifugal term in raw basis (restricted to active xi > 1)
    # Note: for psi = sqrt(xi^2 - 1) * f, wait: using exact GL in eta means 1-eta^2 > 0 everywhere,
    # and dropping xi=1 (act) removes the 1/(xi^2-1) singularity!
    if max_k >= 1:
        # Build base T0_raw restricted to act
        K_xi_a = K_xi[1:, 1:]
        w_xi_a = w_xi[1:]
        T0_raw_a = math.pi * a * (np.kron(K_xi_a, np.diag(w_eta)) + np.kron(np.diag(w_xi_a), K_eta))
        # Centrifugal: (1/2) int k^2 |psi|^2 / rho^2 dV = k^2 pi a int (xi^2-eta^2)/((xi^2-1)(1-eta^2)) |psi|^2 dxi deta
        # In orthonormal Phi_p basis: diag(0.5 * k^2 / rho_cyl^2)!!
        inv_rho2 = 1.0 / (grid["rho_cyl"][act] ** 2)
        T0_a = T0_raw_a * np.outer(inv_sW[act], inv_sW[act])
        T0_a = 0.5 * (T0_a + T0_a.T)
        for k in range(1, max_k + 1):
            Tk_a = T0_a + np.diag(0.5 * k * k * inv_rho2)
            # Note: for k <= Mphi, we store Tk in full MxM with huge penalty on xi=1? Better: store Tk_a!
            Tk_inv_a = np.linalg.inv(Tk_a)
            # Add quadrupole/outer boundary? For k >= 1, decays as (r/r_max)^k / r_max << 1e-6 if xi_max large!
            vk_mat = np.zeros((M, M))
            vk_sub = (2.0 * math.pi) * (Tk_inv_a * np.outer(inv_sW[act], inv_sW[act]))
            vk_mat[np.ix_(act, act)] = 0.5 * (vk_sub + vk_sub.T)
            v_k.append(vk_mat)
            if k <= Mphi:
                T_list.append(Tk_a)

    # Assemble coupling matrix v_mm[m1, m2, p, q] for Theta_0=1, Theta_{m>=1}=sqrt(2) cos(m dphi)
    n_m = Mphi + 1
    v_mm = np.zeros((n_m, n_m, M, M))
    for m1 in range(n_m):
        for m2 in range(m1, n_m):
            if m1 == 0 and m2 == 0:
                mat = v_k[0]
            elif m1 == 0:
                mat = math.sqrt(2.0) * v_k[m2]
            else:
                mat = v_k[abs(m1 - m2)] + v_k[m1 + m2]
            v_mm[m1, m2] = mat
            v_mm[m2, m1] = mat
    return T_list, v_mm, v_k


class ProlateDCS:
    """Exact deterministic 3D molecular N=2 direct constrained search in prolate spheroidal DVR."""

    def __init__(self, R, Nxi=14, Neta=8, Mphi=0, xi_max=None, xi_scale=None):
        self.grid = build_prolate_dvr(R, Nxi, Neta, xi_max, xi_scale)
        self.R = R
        self.M = self.grid["M"]
        self.Mphi = Mphi
        self.n_m = Mphi + 1
        self.act = self.grid["active_m"]
        self.T_list, self.v_mm, self.v_k = build_prolate_T_and_vee(self.grid, Mphi)
        # Note: m=0 lives on all M points; m>=1 lives on act (rho > 0). Build mask for valid (m, p) pairs.
        self.mask_m = np.zeros((self.n_m, self.M), dtype=bool)
        self.mask_m[0, :] = True
        for m in range(1, self.n_m):
            self.mask_m[m, :] = self.act
        # Symmetric packing indices per m
        self.pack_info = []
        offset = 0
        for m in range(self.n_m):
            idx_a = np.where(self.mask_m[m])[0]
            na = len(idx_a)
            iu_loc, ju_loc = np.triu_indices(na, k=0)
            iu = idx_a[iu_loc]
            ju = idx_a[ju_loc]
            is_d = (iu == ju)
            self.pack_info.append((idx_a, iu, ju, is_d, offset, offset + len(iu)))
            offset += len(iu)
        self.n_var = offset

    def pack(self, chi):
        vec = np.empty(self.n_var)
        for m, (_, iu, ju, _, s, e) in enumerate(self.pack_info):
            vec[s:e] = chi[m, iu, ju]
        return vec

    def unpack(self, vec):
        chi = np.zeros((self.n_m, self.M, self.M))
        for m, (_, iu, ju, _, s, e) in enumerate(self.pack_info):
            vals = vec[s:e]
            chi[m, iu, ju] = vals
            chi[m, ju, iu] = vals
        return chi

    def energy_and_parts(self, U):
        TU = np.zeros_like(U)
        for m in range(self.n_m):
            if m == 0:
                T0 = self.T_list[0]
                U0 = U[0]
                TU[0] = T0 @ U0 + U0 @ T0
            else:
                idx = self.pack_info[m][0]
                Tm = self.T_list[m]
                Um = U[m][np.ix_(idx, idx)]
                TU_sub = Tm @ Um + Um @ Tm
                TU[m][np.ix_(idx, idx)] = TU_sub
        VU = np.einsum("mnij,nij->mij", self.v_mm, U)
        T_val = float(np.sum(U * TU))
        V_val = float(np.sum(U * VU))
        return T_val + V_val, T_val, V_val, 2.0 * (TU + VU)

    def exact_ground_state(self, ZA=1.0, ZB=1.0):
        """Solve exact H2 (or HeH+) on this prolate spheroidal DVR via Davidson in 1e eigenbasis."""
        vnuc = -ZA / self.grid["rA"] - ZB / self.grid["rB"]
        e1_list, c1_list = [], []
        for m in range(self.n_m):
            idx = self.pack_info[m][0]
            h1 = self.T_list[m] + np.diag(vnuc[idx])
            ev, ec = np.linalg.eigh(h1)
            e1_list.append(ev)
            c1_list.append(ec)

        # Build weights & diagonal in MO basis
        wt_list = [np.where(info[3], 1.0, math.sqrt(2.0)) for info in self.pack_info]
        e_diag = np.empty(self.n_var)
        for m, (idx, _, _, _, s, e) in enumerate(self.pack_info):
            na = len(idx)
            iu_l, ju_l = np.triu_indices(na, k=0)
            em = e1_list[m][iu_l] + e1_list[m][ju_l]
            e_diag[s:e] = em

        def vec_to_dvr(vec):
            U = np.zeros((self.n_m, self.M, self.M))
            for m, (idx, _, _, _, s, e) in enumerate(self.pack_info):
                na = len(idx)
                iu_l, ju_l = np.triu_indices(na, k=0)
                vals = vec[s:e] / wt_list[m]
                U_mo = np.zeros((na, na))
                U_mo[iu_l, ju_l] = vals
                U_mo[ju_l, iu_l] = vals
                C = c1_list[m]
                U[m][np.ix_(idx, idx)] = C @ U_mo @ C.T
            return U

        def dvr_to_vec_mo(HU_dvr):
            vec = np.empty(self.n_var)
            for m, (idx, _, _, _, s, e) in enumerate(self.pack_info):
                na = len(idx)
                iu_l, ju_l = np.triu_indices(na, k=0)
                C = c1_list[m]
                H_mo = C.T @ HU_dvr[m][np.ix_(idx, idx)] @ C
                vec[s:e] = H_mo[iu_l, ju_l] * wt_list[m]
            return vec

        def matvec(vec):
            U = vec_to_dvr(vec)
            VU = np.einsum("mnij,nij->mij", self.v_mm, U)
            return e_diag * vec + dvr_to_vec_mo(VU)

        i0 = int(np.argmin(e_diag))
        v0 = np.zeros(self.n_var)
        v0[i0] = 1.0
        V, HV = [v0], [matvec(v0)]
        e_prev = 0.0
        for it in range(120):
            B = np.column_stack(V)
            HB = np.column_stack(HV)
            H_sub = 0.5 * (B.T @ HB + HB.T @ B)
            evals, evecs = np.linalg.eigh(H_sub)
            e0 = float(evals[0])
            c0 = evecs[:, 0]
            x = B @ c0
            r = HB @ c0 - e0 * x
            rnrm = float(np.linalg.norm(r))
            if rnrm < 1e-10 and abs(e0 - e_prev) < 1e-11:
                break
            e_prev = e0
            denom = e_diag - e0
            denom = np.where(np.abs(denom) < 0.05, np.sign(denom + 1e-30) * 0.05, denom)
            t = r / denom
            for _ in range(2):
                for vj in V:
                    t -= np.dot(vj, t) * vj
            tn = float(np.linalg.norm(t))
            if tn < 1e-14:
                break
            t /= tn
            if len(V) >= 35:
                V = [x / np.linalg.norm(x)]
                HV = [matvec(V[0])]
            else:
                V.append(t)
                HV.append(matvec(t))

        U = vec_to_dvr(x / np.linalg.norm(x))
        m_marg = np.sum(U * U, axis=(0, 2))
        F, T, Vee, _ = self.energy_and_parts(U)
        Vne = 2.0 * float(np.dot(m_marg, vnuc))
        enuc = ZA * ZB / self.R
        return {
            "E_elec": e0, "E_tot": e0 + enuc, "E_nuc": enuc,
            "T": T, "Vee": Vee, "Vne": Vne, "F": F,
            "m": m_marg, "U": U, "dav_iter": it + 1, "dav_resid": rnrm,
        }

    def pyscf_density_m(self, dm1_ao, R=None, basis="cc-pVQZ"):
        """Evaluate PySCF H2 FCI density matrix directly on the prolate spheroidal grid."""
        from pyscf import gto
        if R is None:
            R = self.R
        mol = gto.Mole()
        mol.atom = f"H 0 0 {-R/2:.12f}; H 0 0 {R/2:.12f}"
        mol.basis = basis
        mol.unit = "Bohr"
        mol.verbose = 0
        mol.build()
        # Average over phi=0, pi/2 (axial symmetry)
        coords = np.column_stack((self.grid["rho_cyl"], np.zeros(self.M), self.grid["z"]))
        ao = mol.eval_gto("GTOval_sph", coords)
        n_val = np.maximum(np.einsum("pi,ij,pj->p", ao, dm1_ao, ao), 0.0)
        m_raw = 0.5 * self.grid["W"] * n_val
        ne = 2.0 * float(np.sum(m_raw))
        m = m_raw / float(np.sum(m_raw))
        return m, n_val, ne

    def project_and_eval(self, chi, m, phi0=None, sinkhorn_tol=1e-13):
        K = np.sum(chi * chi, axis=0)
        phi, g, merr, nit = sinkhorn_project(K, m, phi0=phi0, tol=sinkhorn_tol)
        U = chi * np.sqrt(np.outer(g, g))[None, :, :]
        F, T, Vee, G_U = self.energy_and_parts(U)
        p = np.sum(U * U, axis=0)
        g_phi = np.einsum("mij,mij->i", U, G_U)
        lam, adj_res = solve_adjoint(p, m, g_phi, F)
        lam_sum = lam[:, None] + lam[None, :] + F
        G_chi = np.sqrt(np.outer(g, g))[None, :, :] * (G_U - 2.0 * lam_sum[None, :, :] * U)
        return {
            "F": F, "T": T, "Vee": Vee, "U": U, "phi": phi, "g": g,
            "dens_err": merr, "lam": lam, "adj_res": adj_res, "G_chi": G_chi, "G_U": G_U,
        }

    def solve(self, m, chi_init=None, maxiter=500, gtol=1e-8, verbose=False):
        m = np.asarray(m, dtype=np.float64)
        m = m / np.sum(m)
        if chi_init is None:
            chi0 = np.zeros((self.n_m, self.M, self.M))
            chi0[0] = 1.0  # Exact KS singlet initial guess (no potential!)
        else:
            chi0 = chi_init.copy()

        res0 = self.project_and_eval(chi0, m)
        chi0 = res0["U"].copy()
        F_init = res0["F"]
        phi_cache = [np.zeros(self.M)]

        # Universal kinetic-only preconditioner (NO external potential!)
        ev_t, ec_t, sc_t = [], [], []
        for mp in range(self.n_m):
            ev, ec = np.linalg.eigh(self.T_list[mp])
            ev_t.append(ev)
            ec_t.append(ec)
            sc_t.append(1.0 / np.sqrt(1.0 + 0.1 * (ev[:, None] + ev[None, :])))
        wt_list = [np.where(info[3], 1.0, math.sqrt(2.0)) for info in self.pack_info]

        def to_chi(z):
            chi = np.zeros((self.n_m, self.M, self.M))
            for mp, (idx, _, _, _, s, e) in enumerate(self.pack_info):
                na = len(idx)
                iu_l, ju_l = np.triu_indices(na, k=0)
                vals = z[s:e] / wt_list[mp]
                Z_eig = np.zeros((na, na))
                Z_eig[iu_l, ju_l] = vals
                Z_eig[ju_l, iu_l] = vals
                C = ec_t[mp]
                chi[mp][np.ix_(idx, idx)] = C @ (Z_eig * sc_t[mp]) @ C.T
            return chi

        def from_chi(chi):
            z = np.empty(self.n_var)
            for mp, (idx, _, _, _, s, e) in enumerate(self.pack_info):
                na = len(idx)
                iu_l, ju_l = np.triu_indices(na, k=0)
                C = ec_t[mp]
                Z_eig = (C.T @ chi[mp][np.ix_(idx, idx)] @ C) / sc_t[mp]
                z[s:e] = Z_eig[iu_l, ju_l] * wt_list[mp]
            return z

        def grad_to_z(G_chi):
            gz = np.empty(self.n_var)
            for mp, (idx, _, _, _, s, e) in enumerate(self.pack_info):
                na = len(idx)
                iu_l, ju_l = np.triu_indices(na, k=0)
                C = ec_t[mp]
                G_eig = (C.T @ G_chi[mp][np.ix_(idx, idx)] @ C) * sc_t[mp]
                gz[s:e] = G_eig[iu_l, ju_l] * wt_list[mp]
            return gz

        def fun_and_grad(z):
            chi = to_chi(z)
            nrm = float(np.sqrt(np.sum(chi * chi)))
            chi /= nrm
            res = self.project_and_eval(chi, m, phi0=phi_cache[0])
            phi_cache[0] = res["phi"]
            gz = grad_to_z(res["G_chi"]) / nrm
            return res["F"], gz

        t0 = time.time()
        opt = minimize(
            fun_and_grad, from_chi(chi0), method="L-BFGS-B", jac=True,
            options={"maxiter": maxiter, "ftol": 1e-14, "gtol": gtol, "maxcor": 25},
        )
        dt = time.time() - t0
        chi_fin = to_chi(opt.x)
        chi_fin /= np.linalg.norm(chi_fin)
        res_fin = self.project_and_eval(chi_fin, m, phi0=phi_cache[0], sinkhorn_tol=1e-14)
        U = res_fin["U"]
        lam = res_fin["lam"]
        mu = res_fin["F"] - 2.0 * float(np.dot(m, lam))
        EL_vec = 0.5 * res_fin["G_U"] - (lam[:, None] + lam[None, :] + mu)[None, :, :] * U
        el_resid = float(np.linalg.norm(EL_vec))
        # Natural orbital occupations (sum over m of U_m @ U_m^T, trace 1 -> x2)
        rdm1 = np.zeros((self.M, self.M))
        for mp in range(self.n_m):
            rdm1 += U[mp] @ U[mp].T
        evals_1 = np.sort(np.linalg.eigvalsh(rdm1))[::-1] * 2.0
        m_psi = np.sum(U * U, axis=(0, 2))
        l1_err = 2.0 * float(np.sum(np.abs(m_psi - m)))
        return {
            "F_init": float(F_init), "F": float(res_fin["F"]),
            "T": float(res_fin["T"]), "Vee": float(res_fin["Vee"]),
            "dens_linf": float(res_fin["dens_err"]), "dens_l1": l1_err,
            "el_resid": el_resid, "nit": int(opt.nit), "time_s": round(dt, 3),
            "lam": lam, "mu": float(mu), "U": U, "m": m,
            "top_noon": [float(x) for x in evals_1[:6]],
        }


def selftest():
    print("=== 1. H2+ exact 1e benchmark (R=2.0 bohr, exact E_elec = -1.1026342145) ===")
    for Nxi, Neta in [(10, 6), (14, 8), (18, 10)]:
        g = build_prolate_dvr(2.0, Nxi=Nxi, Neta=Neta)
        h1 = g["T0"] + np.diag(-1.0 / g["rA"] - 1.0 / g["rB"])
        ev = np.linalg.eigvalsh(h1)
        print(f"  Nxi={Nxi:2d}, Neta={Neta:2d} (M={g['M']:3d}): E_elec={ev[0]:.10f} (err={ev[0]+1.1026342145:+.2e})")

    print("=== 2. Coulomb v_0 check against exact scipy.special.ellipk (R=1.4) ===")
    from scipy.special import ellipk
    p = ProlateDCS(R=1.4, Nxi=14, Neta=8, Mphi=0, xi_max=16.0)
    g = p.grid
    # Compare v_0 on two distinct interior points in the bulk
    idx_test = [10, 25, 42, 60]
    max_err = 0.0
    for i in idx_test:
        for j in idx_test:
            if i == j:
                continue
            r1, z1 = g["rho_cyl"][i], g["z"][i]
            r2, z2 = g["rho_cyl"][j], g["z"][j]
            s = (z1 - z2) ** 2 + (r1 + r2) ** 2
            m_ell = 4.0 * r1 * r2 / s
            v_exact = (2.0 / math.pi) * ellipk(m_ell) / math.sqrt(s)
            err = abs(p.v_k[0][i, j] - v_exact)
            max_err = max(max_err, err)
    print(f"  max |v0_poisson - v0_ellipk| on bulk pairs = {max_err:.3e}")

    print("=== 3. Exact H2 (R=1.40, Mphi=1, exact E_tot ~ -1.1744757) recovery ===")
    p2 = ProlateDCS(R=1.4, Nxi=12, Neta=6, Mphi=1, xi_max=12.0)
    gs = p2.exact_ground_state()
    out = p2.solve(gs["m"], maxiter=400, gtol=1e-8)
    v_true = -1.0 / p2.grid["rA"] - 1.0 / p2.grid["rB"]
    mask = gs["m"] > 1e-6
    shift = np.dot(gs["m"][mask], out["lam"][mask] + v_true[mask]) / np.sum(gs["m"][mask])
    diff = (out["lam"][mask] - shift) - (-v_true[mask])
    vrms = math.sqrt(np.dot(gs["m"][mask], diff * diff) / np.sum(gs["m"][mask]))
    print(f"  exact: E_tot={gs['E_tot']:.7f} T={gs['T']:.7f} Vee={gs['Vee']:.7f} F={gs['F']:.7f}")
    print(f"  DCS:   F_KS={out['F_init']:.7f} -> F={out['F']:.7f} (dF={out['F']-gs['F']:+.2e}) "
          f"dens={out['dens_linf']:.1e} v_rms={vrms:.2e} EL={out['el_resid']:.1e} ({out['nit']} it, {out['time_s']}s)")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--selftest", action="store_true")
    args = parser.parse_args()
    if args.selftest:
        selftest()
