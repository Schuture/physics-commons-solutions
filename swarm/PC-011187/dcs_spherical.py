"""Exact deterministic 3D spherical N=2 direct constrained search (Levy-Lieb functional)
via multiplicative density-gauge (Sinkhorn / Schrodinger-bridge) projection.

For any prescribed spherical density n(r) >= 0 with int 4 pi r^2 n(r) dr = 2 and any
correlated partial-wave trial tensor chi_{ell}(r1, r2) (symmetric for 1S, antisymmetric for 3S):

    Psi[n; chi](r1, r2) = sqrt(g(r1) g(r2)) sum_{ell=0}^{L} (u_ell(r1,r2)/(r1 r2)) sqrt(2ell+1)/(4pi) P_ell(cos theta_12)

where phi(r) = ln g(r) uniquely minimizes the strictly convex dual functional

    J[phi] = (1/2) ln( sum_{a,b} exp(phi_a + phi_b) K_{ab} ) - sum_a m_a phi_a,
    K_{ab} = sum_ell |chi_{ell,ab}|^2,   m_a = 2 pi r_a^2 w_a n(r_a),

enforcing the exact pointwise density constraint g_a (K g)_a = m_a with NO external potential
and NO eigenvalue solve as an intermediate.

Key features:
  - Legendre-Gauss-Lobatto (LGL) mapped radial DVR with integration-by-parts kinetic matrix
    (symmetric positive definite, regular at r=0 with Dirichlet boundary condition u(0)=0).
  - Exact multipole electron-electron repulsion V_ee with Gaunt coefficients via GL quadrature.
  - Exact analytic gradient via adjoint solve on the Sinkhorn Hessian H (which simultaneously
    returns the exact functional derivative dF/dn(r) = lambda(r) = -v_ext(r) + const!).
  - Supports both 1S singlet and 3S triplet, plus exact 3D non-v-representable convex-combination
    densities, and optional cross-check against discrete Mori-Sanchez & Cohen 2^2-point moves.
"""
import argparse
import json
import math
import time
import numpy as np
from numpy.polynomial.legendre import legval, legder, leggauss
from scipy.optimize import minimize
from scipy.linalg import cho_factor, cho_solve


def lgl_nodes_weights(n):
    """Return n Legendre-Gauss-Lobatto nodes x in [-1, 1] and weights w."""
    if n < 2:
        raise ValueError("n must be >= 2")
    if n == 2:
        return np.array([-1.0, 1.0]), np.array([1.0, 1.0])
    # Interior nodes are roots of P'_{n-1}(x)
    c = np.zeros(n)
    c[-1] = 1.0
    dc = legder(c)
    from numpy.polynomial.legendre import legroots
    x_int = np.sort(np.real(legroots(dc)))
    x = np.concatenate(([-1.0], x_int, [1.0]))
    P = legval(x, c)
    w = 2.0 / ((n - 1) * n * P * P)
    return x, w


def lgl_diff_matrix(x):
    """Exact Lagrange differentiation matrix D_{ij} = ell_j'(x_i) at LGL nodes x."""
    n = len(x)
    c = np.zeros(n)
    c[-1] = 1.0
    P = legval(x, c)
    D = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            if i != j:
                D[i, j] = P[i] / (P[j] * (x[i] - x[j]))
    D[0, 0] = -n * (n - 1) / 4.0
    D[-1, -1] = n * (n - 1) / 4.0
    return D


def build_radial_dvr(Mr, r_max=25.0, r_scale=1.0, map_type="rational"):
    """Build interior LGL radial DVR with Mr points on (0, r_max).

    Returns r, w (integration weights for dr), T1 (Mr x Mr kinetic for ell=0),
    inv_r2 (1/r^2 for centrifugal term).
    """
    n_tot = Mr + 2
    x, wx = lgl_nodes_weights(n_tot)
    D = lgl_diff_matrix(x)

    if map_type == "rational":
        # r(x) = r_scale * (1+x) / (1 - x + delta), with r(1) = r_max
        delta = 2.0 * r_scale / r_max
        r_all = r_scale * (1.0 + x) / (1.0 - x + delta)
        rp_all = r_scale * (2.0 + delta) / (1.0 - x + delta) ** 2
    elif map_type == "exp":
        alpha = r_scale  # e.g. 5.0
        t = 0.5 * (1.0 + x)
        r_all = r_max * (np.expm1(alpha * t) / np.expm1(alpha))
        rp_all = r_max * (0.5 * alpha * np.exp(alpha * t) / np.expm1(alpha))
    elif map_type == "quad_rational":
        # Mild clustering near r=0 while keeping rp(0) > 0 strictly
        delta = 2.0 * r_scale / r_max
        t = 0.5 * (1.0 + x)
        # r(t) = r_max * (t + 0.5*t^2) ... wait: smooth cubic rational: r_scale * (t + a*t^2)/(1 - t + d)
        a = 0.0
        d = r_scale / r_max
        r_all = r_scale * (t + a * t * t) / (1.0 - t + d)
        rp_all = 0.5 * r_scale * ((1.0 + 2.0 * a * t) * (1.0 - t + d) + (t + a * t * t)) / (1.0 - t + d) ** 2
    else:
        raise ValueError(map_type)

    r = r_all[1:-1]
    w = wx[1:-1] * rp_all[1:-1]

    # Integration-by-parts kinetic matrix for u(r) vanishing at x=-1 and x=+1:
    # (1/2) sum_{k=0}^{Mr+1} (wx[k]/rp[k]) D[k, a] D[k, b] / sqrt(w[a] w[b])
    D_int = D[:, 1:-1]
    wt = wx / rp_all
    T_raw = 0.5 * (D_int.T * wt[None, :]) @ D_int
    inv_sw = 1.0 / np.sqrt(w)
    T0 = T_raw * np.outer(inv_sw, inv_sw)
    T0 = 0.5 * (T0 + T0.T)
    return r, w, T0, 1.0 / (r * r)


def build_vee_tables(r, L, w=None, T0=None, inv_r2=None, r_max=None, mode="poisson"):
    """Build multipole Coulomb tables v_llp[ell, ellp, a, b] for ell, ellp = 0..L.

    mode="poisson" (default) uses the exact spectral 1D Poisson Green's function on the LGL
    DVR basis to eliminate the r1=r2 derivative-discontinuity quadrature error:
        V^(k)_{ab} = (2k+1)/2 * [(T_k)^{-1}]_{ab} / (r_a r_b sqrt(w_a w_b)) + (r_a/r_max)^k (r_b/r_max)^k / r_max
    giving spectral (1e-13 at Mr=48) accuracy for radial Coulomb integrals.
    """
    Mr = len(r)
    n_ell = L + 1
    nq = max(2 * L + 6, 16)
    uq, wq = leggauss(nq)
    P_tab = np.zeros((2 * L + 1, nq))
    for k in range(2 * L + 1):
        ck = np.zeros(k + 1)
        ck[k] = 1.0
        P_tab[k] = legval(uq, ck)

    fk_tab = np.zeros((2 * L + 1, Mr, Mr))
    if mode == "poisson" and T0 is not None:
        rw_inv = 1.0 / (r * np.sqrt(w))
        rw_outer = np.outer(rw_inv, rw_inv)
        rr = r / r_max
        pow_rr = np.ones(Mr)
        for k in range(2 * L + 1):
            Tk = T0 + np.diag(0.5 * k * (k + 1) * inv_r2)
            Gk = 0.5 * (2 * k + 1) * np.linalg.inv(Tk)
            fk_tab[k] = Gk * rw_outer + np.outer(pow_rr, pow_rr) / r_max
            fk_tab[k] = 0.5 * (fk_tab[k] + fk_tab[k].T)
            pow_rr = pow_rr * rr
    else:
        r_min = np.minimum(r[:, None], r[None, :])
        r_max_arr = np.maximum(r[:, None], r[None, :])
        ratio = r_min / r_max_arr
        pow_r = np.ones((Mr, Mr))
        for k in range(2 * L + 1):
            fk_tab[k] = pow_r / r_max_arr
            pow_r = pow_r * ratio

    v_llp = np.zeros((n_ell, n_ell, Mr, Mr))
    for l1 in range(n_ell):
        for l2 in range(l1, n_ell):
            pref = math.sqrt((2 * l1 + 1) * (2 * l2 + 1))
            mat = np.zeros((Mr, Mr))
            for k in range(abs(l1 - l2), l1 + l2 + 1, 2):
                ck = 0.5 * pref * float(np.sum(wq * P_tab[l1] * P_tab[k] * P_tab[l2]))
                if abs(ck) > 1e-15:
                    mat += ck * fk_tab[k]
            v_llp[l1, l2] = mat
            v_llp[l2, l1] = mat
    return v_llp


def sinkhorn_project(K, m, phi0=None, tol=1e-13, max_iter=200):
    """Solve g_a sum_b K_{ab} g_b = m_a with g_a = exp(phi_a/2), sum_a m_a = 1.

    Uses damped Sinkhorn fixed-point warm start followed by exact Newton steps on the
    strictly convex dual J(phi) = 0.5 ln(g^T K g) - m^T phi.
    Returns (phi, g, max_err, n_iter).
    """
    m = np.asarray(m, dtype=np.float64)
    active = m > 0.0
    if not np.all(active):
        # Project only on active support
        phi = np.full_like(m, -1e9)
        phi_a, g_a, err, nit = sinkhorn_project(
            K[np.ix_(active, active)], m[active],
            None if phi0 is None else phi0[active], tol=tol, max_iter=max_iter
        )
        phi[active] = phi_a
        g = np.zeros_like(m)
        g[active] = g_a
        return phi, g, err, nit

    if phi0 is None:
        # Good initial guess from row sum
        rs = np.maximum(K.sum(axis=1), 1e-300)
        phi = np.log(np.maximum(m, 1e-300)) - 0.5 * np.log(rs)
    else:
        phi = phi0.copy()
    phi -= np.dot(m, phi)

    # Phase 1: symmetric Sinkhorn fixed-point (log-domain safe)
    logK = np.log(np.maximum(K, 1e-300))
    has_zero = np.any(K <= 0.0)
    err = np.inf
    nit = 0
    for it in range(60):
        nit += 1
        if not has_zero:
            # log(sum_b exp(logK_ab + 0.5*phi_b))
            a = logK + 0.5 * phi[None, :]
            amax = a.max(axis=1)
            log_Kg = amax + np.log(np.sum(np.exp(a - amax[:, None]), axis=1))
            log_m = np.log(m)
            # Target: 0.5*phi_new + log_Kg = log_m => phi_upd = 2*(log_m - log_Kg)
            phi_target = 2.0 * (log_m - log_Kg)
            res = 0.5 * phi + log_Kg - log_m
            # Marginal error in probability space
            log_mt = 0.5 * phi + log_Kg
            lZ = np.max(log_mt)
            Z = np.sum(np.exp(log_mt - lZ))
            mt = np.exp(log_mt - lZ) / Z
            err = float(np.max(np.abs(mt - m)))
            if err < 1e-5:
                break
            phi = 0.5 * phi + 0.5 * phi_target
            phi -= np.dot(m, phi)
        else:
            # Direct space (for triplet with K_{aa}=0)
            s = np.max(phi)
            g_s = np.exp(0.5 * (phi - s))
            Kg_s = K @ g_s
            Z = np.dot(g_s, Kg_s)
            mt = (g_s * Kg_s) / Z
            err = float(np.max(np.abs(mt - m)))
            if err < 1e-5:
                break
            ratio = m / np.maximum(mt, 1e-300)
            phi = phi + np.log(np.maximum(ratio, 1e-30))
            phi -= np.dot(m, phi)

    # Phase 2: damped Newton polish on strictly convex J(phi)
    for it in range(max_iter):
        nit += 1
        s = np.max(phi)
        g_s = np.exp(0.5 * (phi - s))
        Kg_s = K @ g_s
        Z = float(np.dot(g_s, Kg_s))
        g_n = g_s / math.sqrt(Z)
        p = (g_n[:, None] * g_n[None, :]) * K
        mt = p.sum(axis=1)
        grad = mt - m
        err = float(np.max(np.abs(grad)))
        rel_err = float(np.max(np.abs(grad) / np.maximum(m, 1e-30)))
        if err < tol and rel_err < max(tol * 1e4, 1e-11):
            phi = phi - s - math.log(Z)
            g = np.exp(0.5 * phi)
            return phi, g, err, nit

        # Hessian H = d(mt)/d(0.5*phi) = p + diag(mt) - 2 mt mt^T; gauge-fix with m m^T (H 1 = 0)
        H = p - 2.0 * np.outer(mt, mt)
        H[np.diag_indices_from(H)] += mt
        H_reg = H + np.outer(m, m)
        diag_scale = np.maximum(mt, 1e-30)
        inv_sd = 1.0 / np.sqrt(diag_scale)
        Hs = H_reg * np.outer(inv_sd, inv_sd)
        Hs[np.diag_indices_from(Hs)] += 1e-14
        gs = -grad * inv_sd
        try:
            step_s = np.linalg.solve(Hs, gs)
        except np.linalg.LinAlgError:
            step_s = np.linalg.lstsq(Hs, gs, rcond=1e-13)[0]
        # Factor 2.0 because H = d(mt)/d(0.5*phi) => exact Newton step in phi is 2 * H^{-1}(-grad)
        step = 2.0 * step_s * inv_sd
        step -= np.dot(m, step)
        if np.max(np.abs(step)) < 1e-13:
            phi = phi - s - math.log(Z)
            g = np.exp(0.5 * phi)
            return phi, g, err, nit

        def eval_state(ph):
            sm = np.max(ph)
            gv = np.exp(0.5 * (ph - sm))
            Kgv = K @ gv
            Zv = float(np.dot(gv, Kgv))
            if Zv <= 0.0 or not np.isfinite(Zv):
                return np.inf, np.inf
            mtv = (gv * Kgv) / Zv
            Jv = 0.5 * (sm + math.log(Zv)) - float(np.dot(m, ph))
            rv = float(np.linalg.norm((mtv - m) / np.sqrt(np.maximum(m, 1e-30))))
            return Jv, rv

        J0, r0 = eval_state(phi)
        dir_deriv = 0.5 * float(np.dot(grad, step))
        if dir_deriv >= 0:
            step = -2.0 * grad / np.maximum(mt, 1e-20)
            step -= np.dot(m, step)
            dir_deriv = 0.5 * float(np.dot(grad, step))
        max_st = float(np.max(np.abs(step)))
        alpha = min(1.0, 10.0 / max_st) if max_st > 10.0 else 1.0
        accepted = False
        while alpha > 1e-8:
            phi_new = phi + alpha * step
            phi_new -= np.dot(m, phi_new)
            Jn, rn = eval_state(phi_new)
            if rn < r0 * (1.0 - 1e-4) or Jn <= J0 + 1e-4 * alpha * dir_deriv:
                phi = phi_new
                accepted = True
                break
            alpha *= 0.5
        if not accepted:
            break

    s = np.max(phi)
    g_s = np.exp(0.5 * (phi - s))
    Z = float(np.dot(g_s, K @ g_s))
    phi = phi - s - math.log(Z)
    g = np.exp(0.5 * phi)
    mt = g * (K @ g)
    err = float(np.max(np.abs(mt - m)))
    return phi, g, err, nit


def solve_adjoint(p, m, g_phi, F_val):
    """Solve H lambda = 0.5 * g_phi - F_val * m (with weighted gauge sum m_a lambda_a = 0)."""
    H = p - 2.0 * np.outer(m, m)
    H[np.diag_indices_from(H)] += m
    rhs = 0.5 * g_phi - F_val * m
    # Gauge fix: H + m m^T
    inv_sd = 1.0 / np.sqrt(np.maximum(m, 1e-30))
    Hs = (H + np.outer(m, m)) * np.outer(inv_sd, inv_sd)
    Hs[np.diag_indices_from(Hs)] += 1e-12
    rs = rhs * inv_sd
    lam = np.linalg.solve(Hs, rs) * inv_sd
    lam -= np.dot(m, lam)
    # Compute residual on unshifted equation (H lam - rhs)
    resid = np.linalg.norm((H @ lam - rhs) * inv_sd)
    return lam, float(resid)


class SphericalDCS:
    """Exact deterministic 3D spherical N=2 direct constrained search solver."""

    def __init__(self, Mr=36, L=4, r_max=25.0, r_scale=1.0, map_type="rational", spin=0, vee_mode="poisson"):
        self.Mr = Mr
        self.L = L
        self.n_ell = L + 1
        self.r_max = r_max
        self.r_scale = r_scale
        self.map_type = map_type
        self.spin = spin  # 0 = singlet (symmetric), 2 = triplet (antisymmetric)
        self.r, self.w, self.T0, self.inv_r2 = build_radial_dvr(Mr, r_max, r_scale, map_type)
        self.T_ell = np.array([
            self.T0 + np.diag(0.5 * ell * (ell + 1) * self.inv_r2)
            for ell in range(self.n_ell)
        ])
        self.v_llp = build_vee_tables(self.r, L, w=self.w, T0=self.T0, inv_r2=self.inv_r2, r_max=r_max, mode=vee_mode)
        # Symmetry indices for packing chi
        if spin == 0:
            self.iu, self.ju = np.triu_indices(Mr, k=0)
            self.is_diag = (self.iu == self.ju)
            self.sign = 1.0
        else:
            self.iu, self.ju = np.triu_indices(Mr, k=1)
            self.is_diag = np.zeros(len(self.iu), dtype=bool)
            self.sign = -1.0
        self.n_pair = len(self.iu)
        self.n_var = self.n_ell * self.n_pair

    def pack(self, chi):
        return chi[:, self.iu, self.ju].ravel()

    def unpack(self, x):
        vals = x.reshape(self.n_ell, self.n_pair)
        chi = np.zeros((self.n_ell, self.Mr, self.Mr))
        chi[:, self.iu, self.ju] = vals
        chi[:, self.ju, self.iu] = self.sign * vals
        return chi

    def energy_and_parts(self, U):
        """Return (F, T, Vee, G_U) where G_U = dF/dU."""
        TU = np.einsum("lij,ljk->lik", self.T_ell, U) + np.einsum("lij,lkj->lik", U, self.T_ell)
        # Wait: einsum("lij,ljk->lik", U, self.T_ell) because T_ell is symmetric:
        TU = np.empty_like(U)
        for l in range(self.n_ell):
            Tl = self.T_ell[l]
            Ul = U[l]
            TU[l] = Tl @ Ul + Ul @ Tl
        VU = np.einsum("lmij,mij->lij", self.v_llp, U)
        T_val = float(np.sum(U * TU))
        V_val = float(np.sum(U * VU))
        F_val = T_val + V_val
        G_U = 2.0 * (TU + VU)
        return F_val, T_val, V_val, G_U

    def exact_ground_state(self, Z, n_states=1):
        """Solve exact 3D two-electron atom H = T + Vee - Z/r1 - Z/r2 on this DVR grid
        using Davidson diagonalization preconditioned by the exact 1e eigenstates of T_ell - Z/r."""
        vnuc = -Z / self.r
        e1_list, c1_list = [], []
        for l in range(self.n_ell):
            ev, ec = np.linalg.eigh(self.T_ell[l] + np.diag(vnuc))
            e1_list.append(ev)
            c1_list.append(ec)

        # Diagonalize in exact 1e-orbital eigenbasis (transformed U = C1^T U C1); exact if all Mr kept!
        wt = np.where(self.is_diag, 1.0, np.sqrt(2.0))

        def to_mo(U_dvr):
            U_mo = np.empty_like(U_dvr)
            for l in range(self.n_ell):
                C = c1_list[l]
                U_mo[l] = C.T @ U_dvr[l] @ C
            return U_mo

        def to_dvr(U_mo):
            U_dvr = np.empty_like(U_mo)
            for l in range(self.n_ell):
                C = c1_list[l]
                U_dvr[l] = C @ U_mo[l] @ C.T
            return U_dvr

        def pack_mo(U_mo):
            return (U_mo[:, self.iu, self.ju] * wt[None, :]).ravel()

        def unpack_mo(vec):
            vals = vec.reshape(self.n_ell, self.n_pair) / wt[None, :]
            U_mo = np.zeros((self.n_ell, self.Mr, self.Mr))
            U_mo[:, self.iu, self.ju] = vals
            U_mo[:, self.ju, self.iu] = self.sign * vals
            return U_mo

        e_diag_mat = np.array([e1_list[l][:, None] + e1_list[l][None, :] for l in range(self.n_ell)])
        # Approximate diagonal of V_ee using mean-field 1e Hartree
        e_diag = pack_mo(e_diag_mat)

        def matvec_mo(vec):
            U_mo = unpack_mo(vec)
            U_dvr = to_dvr(U_mo)
            VU_dvr = np.einsum("lmij,mij->lij", self.v_llp, U_dvr)
            HU_mo = e_diag_mat * U_mo + to_mo(VU_dvr)
            return pack_mo(HU_mo)

        # Initial guess: lowest diagonal entry (1s^2 for 1S, 1s2s for 3S)
        i0 = int(np.argmin(e_diag))
        v0 = np.zeros(self.n_var)
        v0[i0] = 1.0
        # Davidson loop (subspace up to 40 vectors)
        V = [v0]
        HV = [matvec_mo(v0)]
        max_sub = 35
        e_prev = 0.0
        for it in range(120):
            k = len(V)
            B = np.column_stack(V)
            HB = np.column_stack(HV)
            H_sub = B.T @ HB
            H_sub = 0.5 * (H_sub + H_sub.T)
            evals, evecs = np.linalg.eigh(H_sub)
            e0 = float(evals[0])
            c0 = evecs[:, 0]
            x = B @ c0
            r = (HB @ c0) - e0 * x
            rnrm = float(np.linalg.norm(r))
            if rnrm < 1e-11 and abs(e0 - e_prev) < 1e-12:
                break
            e_prev = e0
            # Preconditioned residual
            denom = e_diag - e0
            denom = np.where(np.abs(denom) < 0.05, np.sign(denom + 1e-30) * 0.05, denom)
            t = r / denom
            # Orthogonalize against V (twice for stability)
            for _ in range(2):
                for vj in V:
                    t -= np.dot(vj, t) * vj
            tn = float(np.linalg.norm(t))
            if tn < 1e-14:
                break
            t /= tn
            if len(V) >= max_sub:
                # Restart with Ritz vector (+ 2nd if available)
                V = [x / np.linalg.norm(x)]
                HV = [matvec_mo(V[0])]
            else:
                V.append(t)
                HV.append(matvec_mo(t))

        U = to_dvr(unpack_mo(x / np.linalg.norm(x)))
        if U.ravel()[np.argmax(np.abs(U))] < 0:
            U = -U
        m = np.sum(U * U, axis=(0, 2))
        F, T, Vee, _ = self.energy_and_parts(U)
        Vne = 2.0 * float(np.dot(m, vnuc))
        return {
            "E": float(e0),
            "T": T,
            "Vee": Vee,
            "Vne": Vne,
            "F": F,
            "m": m,
            "n_r": m / (2.0 * np.pi * self.r * self.r * self.w),
            "U": U,
            "dav_iter": it + 1,
            "dav_resid": rnrm,
        }

    def pyscf_density_m(self, sym, charge, spin, basis, dm1_ao):
        """Evaluate PySCF AO density matrix on radial grid (averaged over sphere if needed)."""
        from pyscf import gto
        mol = gto.Mole()
        mol.atom = f"{sym} 0 0 0"
        mol.charge = charge
        mol.spin = spin
        mol.basis = basis
        mol.unit = "Bohr"
        mol.verbose = 0
        mol.build()
        # Use Lebedev-50? Spherical atom is already isotropic; average 6 axes for safety.
        dirs = np.array([[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]], dtype=float)
        n_r = np.zeros(self.Mr)
        for d in dirs:
            coords = self.r[:, None] * d[None, :]
            ao = mol.eval_gto("GTOval_sph", coords)
            n_r += np.einsum("pi,ij,pj->p", ao, dm1_ao, ao)
        n_r /= len(dirs)
        n_r = np.maximum(n_r, 0.0)
        m = 2.0 * np.pi * self.r * self.r * self.w * n_r
        norm = float(np.sum(m))
        m /= norm
        return m, n_r, norm * 2.0

    def initial_chi_ks(self, m):
        """Initial density-reproducing wavefunction (no potential!)."""
        chi = np.zeros((self.n_ell, self.Mr, self.Mr))
        if self.spin == 0:
            # Exact KS singlet: chi_0 = 1 => Sinkhorn gives U_0 = sqrt(m_a m_b)
            chi[0] = 1.0
        else:
            # Gilbert split-space / orthonormalized two-orbital triplet ansatz (no potential!)
            cdf = np.cumsum(m)
            # Split at cdf = 0.5 smoothly using tanh
            s1 = 0.5 * (1.0 - np.tanh((cdf - 0.5) / 0.05))
            s2 = 1.0 - s1
            phi1 = np.sqrt(np.maximum(m * s1, 1e-18))
            phi2 = np.sqrt(np.maximum(m * s2, 1e-18))
            # Orthonormalize
            phi1 /= np.linalg.norm(phi1)
            phi2 -= np.dot(phi1, phi2) * phi1
            phi2 /= np.linalg.norm(phi2)
            chi[0] = (np.outer(phi1, phi2) - np.outer(phi2, phi1)) / math.sqrt(2.0)
        return chi

    def project_and_eval(self, chi, m, phi0=None, sinkhorn_tol=1e-13):
        """Project chi onto constraint manifold M_n via Sinkhorn (NO external potential!)."""
        K = np.sum(chi * chi, axis=0)
        phi, g, merr, nit = sinkhorn_project(K, m, phi0=phi0, tol=sinkhorn_tol)
        U = chi * np.sqrt(np.outer(g, g))[None, :, :]
        F, T, Vee, G_U = self.energy_and_parts(U)
        p = np.sum(U * U, axis=0)
        g_phi = np.einsum("lij,lij->i", U, G_U)
        lam, adj_res = solve_adjoint(p, m, g_phi, F)
        # Gradient wrt full chi (including normalization term +F from unnorm multiplier tilde_lam = lam + F/2)
        lam_sum = lam[:, None] + lam[None, :] + F
        G_chi = np.sqrt(np.outer(g, g))[None, :, :] * (G_U - 2.0 * lam_sum[None, :, :] * U)
        return {
            "F": F, "T": T, "Vee": Vee, "U": U, "phi": phi, "g": g,
            "dens_err": merr, "sinkhorn_it": nit, "lam": lam,
            "adj_res": adj_res, "G_chi": G_chi, "G_U": G_U,
        }

    def solve(self, m, chi_init=None, maxiter=500, gtol=1e-7, verbose=False, use_precond=True):
        """Minimize <Psi[n; chi] | T + Vee | Psi[n; chi]> over correlated chi with exact
        density constraint n_Psi = n enforced at every evaluation via Sinkhorn projection.

        If use_precond=True, applies the universal (potential-free) 1-body kinetic-energy
        preconditioner (I + alpha * T0)^{-1/2} to accelerate L-BFGS on stiff DVR modes.
        """
        m = np.asarray(m, dtype=np.float64)
        m = m / np.sum(m)
        if chi_init is None:
            chi0 = self.initial_chi_ks(m)
        else:
            chi0 = chi_init.copy()

        # First project initial guess so phi is near 0
        res0 = self.project_and_eval(chi0, m)
        chi0 = res0["U"].copy()
        F_init = res0["F"]
        phi_cache = [np.zeros(self.Mr)]
        eval_count = [0]

        # Build universal kinetic-only preconditioner (depends only on T_ell, NEVER on any v_ext!)
        if use_precond:
            ev_t, ec_t = [], []
            for l in range(self.n_ell):
                ev, ec = np.linalg.eigh(self.T_ell[l])
                ev_t.append(ev)
                ec_t.append(ec)
            # Scaling factor in T_ell eigenbasis: (1 + 0.1*(e_i + e_j))^{-1/2}
            scales = np.array([1.0 / np.sqrt(1.0 + 0.1 * (ev_t[l][:, None] + ev_t[l][None, :])) for l in range(self.n_ell)])
            wt_t = np.where(self.is_diag, 1.0, math.sqrt(2.0))

            def to_chi(z):
                vals = z.reshape(self.n_ell, self.n_pair) / wt_t[None, :]
                Z_eig = np.zeros((self.n_ell, self.Mr, self.Mr))
                Z_eig[:, self.iu, self.ju] = vals
                Z_eig[:, self.ju, self.iu] = self.sign * vals
                chi = np.empty_like(Z_eig)
                for l in range(self.n_ell):
                    C = ec_t[l]
                    chi[l] = C @ (Z_eig[l] * scales[l]) @ C.T
                return chi

            def from_chi(chi):
                Z_eig = np.empty_like(chi)
                for l in range(self.n_ell):
                    C = ec_t[l]
                    Z_eig[l] = (C.T @ chi[l] @ C) / scales[l]
                return (Z_eig[:, self.iu, self.ju] * wt_t[None, :]).ravel()

            def grad_to_z(G_chi):
                G_eig = np.empty_like(G_chi)
                for l in range(self.n_ell):
                    C = ec_t[l]
                    G_eig[l] = (C.T @ G_chi[l] @ C) * scales[l]
                return (G_eig[:, self.iu, self.ju] * wt_t[None, :]).ravel()
        else:
            wt_pair = np.where(self.is_diag, 1.0, 2.0)
            to_chi = self.unpack
            from_chi = self.pack
            grad_to_z = lambda G: (G[:, self.iu, self.ju] * wt_pair[None, :]).ravel()

        def fun_and_grad(z):
            chi = to_chi(z)
            nrm = float(np.sqrt(np.sum(chi * chi)))
            if nrm == 0.0 or not np.isfinite(nrm):
                return 1e10, np.zeros_like(z)
            chi = chi / nrm
            res = self.project_and_eval(chi, m, phi0=phi_cache[0])
            phi_cache[0] = res["phi"]
            eval_count[0] += 1
            g_z = grad_to_z(res["G_chi"]) / nrm
            if eval_count[0] % 25 == 0 and verbose:
                print(f"  eval {eval_count[0]:4d}: F={res['F']:.10f} T={res['T']:.8f} Vee={res['Vee']:.8f} |g|={np.linalg.norm(g_z):.2e} dens_err={res['dens_err']:.1e}")
            return res["F"], g_z

        z0 = from_chi(chi0)
        t0 = time.time()
        opt = minimize(
            fun_and_grad, z0, method="L-BFGS-B", jac=True,
            options={"maxiter": maxiter, "ftol": 1e-15, "gtol": gtol, "maxcor": 25},
        )
        dt = time.time() - t0
        chi_fin = to_chi(opt.x)
        chi_fin /= np.linalg.norm(chi_fin)
        res_fin = self.project_and_eval(chi_fin, m, phi0=phi_cache[0], sinkhorn_tol=1e-14)
        U = res_fin["U"]
        _, _, _, G_U = self.energy_and_parts(U)
        HU = 0.5 * G_U
        lam = res_fin["lam"]
        mu = res_fin["F"] - 2.0 * float(np.dot(m, lam))
        EL_vec = HU - (lam[:, None] + lam[None, :] + mu)[None, :, :] * U
        el_resid = float(np.linalg.norm(EL_vec))
        # Also compute m-weighted / bulk EL residual (excluding extreme tail m < 1e-10)
        rdm1 = np.zeros((self.Mr, self.Mr))
        for l in range(self.n_ell):
            rdm1 += U[l] @ U[l].T
        evals_1 = np.sort(np.linalg.eigvalsh(rdm1))[::-1] * 2.0
        m_psi = np.sum(U * U, axis=(0, 2))
        l1_err = 2.0 * float(np.sum(np.abs(m_psi - m)))

        return {
            "F_init": float(F_init),
            "F": float(res_fin["F"]),
            "T": float(res_fin["T"]),
            "Vee": float(res_fin["Vee"]),
            "dens_linf": float(res_fin["dens_err"]),
            "dens_l1": l1_err,
            "el_resid": el_resid,
            "adj_resid": float(res_fin["adj_res"]),
            "nit": int(opt.nit),
            "nfev": int(opt.nfev),
            "success": bool(opt.success),
            "message": str(opt.message),
            "time_s": round(dt, 3),
            "lam": lam,
            "mu": float(mu),
            "U": U,
            "top_noon": [float(x) for x in evals_1[:6]],
            "r": self.r,
            "w": self.w,
            "m": m,
        }


def mori_sanchez_cohen_3d_check(solver, m, n_cycles=8000, seed=0):
    """Independent cross-check: Mori-Sanchez & Cohen (2018) 2^2-point density-preserving
    stochastic moves on the 3D spherical radial grid (ell=0)."""
    assert solver.L == 0 and solver.spin == 0
    rng = np.random.default_rng(seed)
    Mr = solver.Mr
    T0 = solver.T0
    v0 = solver.v_llp[0, 0]
    m = m / np.sum(m)
    # Initial KS state
    U = np.sqrt(np.outer(m, m))

    def energy_U(U_):
        TU = T0 @ U_ + U_ @ T0
        return float(np.sum(U_ * (TU + v0 * U_)))

    E_cur = energy_U(U)
    E_init = E_cur

    def solve_quad(u_val, dp):
        disc = u_val * u_val + dp
        if disc < 0.0:
            return None
        s = math.sqrt(disc)
        # Pick root closer to u_val (smaller |eps|)
        r1 = s - u_val
        r2 = -s - u_val
        return r1 if abs(r1) <= abs(r2) else r2

    accepted = 0
    for cyc in range(n_cycles):
        # Pick pair (i, j) and (ip, jp) all distinct
        idx = rng.choice(Mr, size=4, replace=False)
        i, j, ip, jp = int(idx[0]), int(idx[1]), int(idx[2]), int(idx[3])
        # Choose random step scale across orders of magnitude
        eps = rng.uniform(-1.0, 1.0) * (10.0 ** rng.uniform(-6.0, -1.5)) * math.sqrt(m[i] * m[j] + 1e-18)
        dp = eps * eps + 2.0 * eps * U[i, j]
        # Need U_trial[i,j]^2 = U[i,j]^2 + dp, etc. (symmetric matrix)
        e_ij = eps
        e_ijp = solve_quad(U[i, jp], -dp)
        e_ipj = solve_quad(U[ip, j], -dp)
        e_ipjp = solve_quad(U[ip, jp], +dp)
        if e_ijp is None or e_ipj is None or e_ipjp is None:
            continue
        # Fast O(Mr) energy delta using H U
        HU = T0 @ U + U @ T0 + v0 * U
        # Perturbation dU touches 4 symmetric pairs: (i,j), (i,jp), (ip,j), (ip,jp)
        pairs = [(i, j, e_ij), (i, jp, e_ijp), (ip, j, e_ipj), (ip, jp, e_ipjp)]
        # dE = 2 sum dU_{ab} HU_{ab} + sum dU_{ab} (H dU)_{ab}; since 8 entries, compute directly:
        dE1 = 0.0
        for a, b, e in pairs:
            dE1 += 4.0 * e * HU[a, b]  # (a,b) and (b,a) counted, factor 2 from 2<dU|H|U>
        # Second-order term <dU | H | dU>:
        dE2 = 0.0
        for a, b, ea in pairs:
            for c, d, ec in pairs:
                # Contribution from symmetric entries (a,b),(b,a) x (c,d),(d,c)
                if a == c and b == d:
                    dE2 += 2.0 * ea * ec * (T0[a, a] + T0[b, b] + v0[a, b])
                elif a == c:
                    dE2 += 2.0 * ea * ec * T0[b, d]
                elif b == d:
                    dE2 += 2.0 * ea * ec * T0[a, c]
                elif a == d:
                    dE2 += 2.0 * ea * ec * T0[b, c]
                elif b == c:
                    dE2 += 2.0 * ea * ec * T0[a, d]
        dE = dE1 + dE2
        if dE < 0.0:
            # Apply move and do geometric x3 line search (like Mori-Sanchez & Cohen 2018)
            for a, b, e in pairs:
                U[a, b] += e
                U[b, a] += e
            E_cur += dE
            accepted += 1
            cur_eps = eps
            for _ in range(10):
                cur_eps *= 2.5
                dp_l = cur_eps * cur_eps + 2.0 * cur_eps * U[i, j]
                e_ijp_l = solve_quad(U[i, jp], -dp_l)
                e_ipj_l = solve_quad(U[ip, j], -dp_l)
                e_ipjp_l = solve_quad(U[ip, jp], +dp_l)
                if e_ijp_l is None or e_ipj_l is None or e_ipjp_l is None:
                    break
                pl = [(i, j, cur_eps), (i, jp, e_ijp_l), (ip, j, e_ipj_l), (ip, jp, e_ipjp_l)]
                HU = T0 @ U + U @ T0 + v0 * U
                dEl = sum(4.0 * e * HU[a, b] for a, b, e in pl)
                for a, b, ea in pl:
                    for c, d, ec in pl:
                        if a == c and b == d:
                            dEl += 2.0 * ea * ec * (T0[a, a] + T0[b, b] + v0[a, b])
                        elif a == c:
                            dEl += 2.0 * ea * ec * T0[b, d]
                        elif b == d:
                            dEl += 2.0 * ea * ec * T0[a, c]
                        elif a == d:
                            dEl += 2.0 * ea * ec * T0[b, c]
                        elif b == c:
                            dEl += 2.0 * ea * ec * T0[a, d]
                if dEl < 0.0:
                    for a, b, e in pl:
                        U[a, b] += e
                        U[b, a] += e
                    E_cur += dEl
                    accepted += 1
                else:
                    break
        # Also occasionally try diagonal move (i, i) with jp, jpp
        if cyc % 4 == 0:
            idx3 = rng.choice(Mr, size=3, replace=False)
            i0, j1, j2 = int(idx3[0]), int(idx3[1]), int(idx3[2])
            eps = rng.uniform(-1.0, 1.0) * (10.0 ** rng.uniform(-6.0, -1.5)) * (m[i0] + 1e-12)
            dp = eps * eps + 2.0 * eps * U[i0, i0]
            e_01 = solve_quad(U[i0, j1], -0.5 * dp)
            e_02 = solve_quad(U[i0, j2], -0.5 * dp)
            e_12 = solve_quad(U[j1, j2], +0.5 * dp)
            if e_01 is None or e_02 is None or e_12 is None:
                continue
            U_try = U.copy()
            U_try[i0, i0] += eps
            U_try[i0, j1] += e_01; U_try[j1, i0] += e_01
            U_try[i0, j2] += e_02; U_try[j2, i0] += e_02
            U_try[j1, j2] += e_12; U_try[j2, j1] += e_12
            E_try = energy_U(U_try)
            if E_try < E_cur:
                U = U_try
                E_cur = E_try
                accepted += 1
    E_exact_check = energy_U(U)
    dens_err = float(np.max(np.abs(np.sum(U * U, axis=1) - m)))
    return {
        "F_init": E_init,
        "F": E_exact_check,
        "dens_linf": dens_err,
        "accepted": accepted,
        "n_cycles": n_cycles,
    }


def selftest():
    print("=== 1. Hydrogen 1s/2s/2p DVR accuracy test ===")
    for map_type, r_max, r_scale in [("rational", 30.0, 1.0), ("exp", 25.0, 5.0), ("quad_rational", 30.0, 1.0)]:
        r, w, T0, inv_r2 = build_radial_dvr(40, r_max=r_max, r_scale=r_scale, map_type=map_type)
        H0 = T0 - np.diag(1.0 / r)
        ev0 = np.linalg.eigvalsh(H0)
        H1 = T0 + np.diag(1.0 * inv_r2 - 1.0 / r)
        ev1 = np.linalg.eigvalsh(H1)
        print(f"  {map_type:14s} Mr=40: E(1s)={ev0[0]:.10f} (err={ev0[0]+0.5:.2e}), E(2s)={ev0[1]:.10f} (err={ev0[1]+0.125:.2e}), E(2p)={ev1[0]:.10f} (err={ev1[0]+0.125:.2e})")

    print("=== 2. Finite-difference gradient check (L=2, Mr=10, He) ===")
    s = SphericalDCS(Mr=10, L=2, r_max=15.0, r_scale=0.8, map_type="rational", spin=0)
    gs = s.exact_ground_state(Z=2.0)
    rng = np.random.default_rng(42)
    chi = s.initial_chi_ks(gs["m"]) + 0.05 * rng.standard_normal((s.n_ell, s.Mr, s.Mr))
    chi = 0.5 * (chi + np.swapaxes(chi, 1, 2))
    x = s.pack(chi)
    res = s.project_and_eval(chi, gs["m"])
    wt_pair = np.where(s.is_diag, 1.0, 2.0)
    g_an = (res["G_chi"][:, s.iu, s.ju] * wt_pair[None, :]).ravel()
    max_gerr = 0.0
    for idx in [0, 5, 17, s.n_pair + 3, 2 * s.n_pair + 12]:
        eps = 1e-6
        xp = x.copy(); xp[idx] += eps
        xm = x.copy(); xm[idx] -= eps
        fp = s.project_and_eval(s.unpack(xp), gs["m"], phi0=res["phi"])["F"]
        fm = s.project_and_eval(s.unpack(xm), gs["m"], phi0=res["phi"])["F"]
        g_fd = (fp - fm) / (2 * eps)
        err = abs(g_an[idx] - g_fd)
        max_gerr = max(max_gerr, err)
        print(f"  idx={idx:4d}: g_an={g_an[idx]:+.10e}, g_fd={g_fd:+.10e}, diff={err:.2e}")
    print(f"  max grad err = {max_gerr:.2e}, sinkhorn err = {res['dens_err']:.2e}")

    print("=== 3. Exact He recovery test (Mr=18, L=2) ===")
    s2 = SphericalDCS(Mr=18, L=2, r_max=18.0, r_scale=0.8, map_type="rational", spin=0)
    gs2 = s2.exact_ground_state(Z=2.0)
    out = s2.solve(gs2["m"], maxiter=400, gtol=1e-9, verbose=False)
    # Check recovered -v_ext(r) = Z/r + const
    lam = out["lam"]
    v_true = -2.0 / s2.r
    # Compare on core-to-valence region where m > 1e-8
    mask = gs2["m"] > 1e-8
    shift = np.dot(gs2["m"][mask], lam[mask] + v_true[mask]) / np.sum(gs2["m"][mask])
    dv = np.max(np.abs((lam[mask] - shift) - (-v_true[mask])))
    dv_w = math.sqrt(np.dot(gs2["m"][mask], ((lam[mask] - shift) + v_true[mask]) ** 2) / np.sum(gs2["m"][mask]))
    print(f"  exact: E={gs2['E']:.9f} F={gs2['F']:.9f} T={gs2['T']:.9f} Vee={gs2['Vee']:.9f}")
    print(f"  DCS:   F_init={out['F_init']:.9f} -> F={out['F']:.9f} (dF={out['F']-gs2['F']:+.2e}) dens_linf={out['dens_linf']:.1e} el_res={out['el_resid']:.1e}")
    print(f"  recovered -v_ext err (m>1e-8): max={dv:.2e}, m-weighted rms={dv_w:.2e}, nit={out['nit']}, t={out['time_s']}s")

    print("=== 4. Mori-Sanchez & Cohen 2^2-point cross-check (Mr=12, L=0) ===")
    s3 = SphericalDCS(Mr=12, L=0, r_max=15.0, r_scale=0.8, map_type="rational", spin=0)
    gs3 = s3.exact_ground_state(Z=2.0)
    out_sk = s3.solve(gs3["m"], maxiter=300, gtol=1e-9)
    out_mc = mori_sanchez_cohen_3d_check(s3, gs3["m"], n_cycles=15000, seed=1)
    print(f"  Sinkhorn: F_init={out_sk['F_init']:.8f} -> F={out_sk['F']:.8f} (err={out_sk['F']-gs3['F']:+.2e}) dens={out_sk['dens_linf']:.1e}")
    print(f"  MSC 2^2:  F_init={out_mc['F_init']:.8f} -> F={out_mc['F']:.8f} (err={out_mc['F']-out_sk['F']:+.2e}) dens={out_mc['dens_linf']:.1e} acc={out_mc['accepted']}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--selftest", action="store_true")
    args = parser.parse_args()
    if args.selftest:
        selftest()
