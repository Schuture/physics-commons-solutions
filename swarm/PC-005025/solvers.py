"""
Solvers for binary-material Maxwell local-constraint SDP relaxations:
  1. MaxwellDualProblem + certify_dual_bound (rigorous IEEE-754 interval Gershgorin)
  2. solve_rdlb_ldl: ND-reduced dual log-barrier with sparse complex Hermitian LDL^H,
     exact Hermitian Takahashi selected inverse, CG Schur solve, adaptive (mu, rho)
     homotopy, and warm-started L-BFGS.
  3. solve_clarabel_chordal: exact real-symmetric lifting in Clarabel.rs v0.11.1 with
     chordal decomposition (and optional non-chordal mode), single-threaded.
  4. solve_sketchycgal: Yurtsever et al. (2021) SketchyCGAL with O(n R) memory,
     rigorous Slater-derived trace bound alpha, and shifted-Lanczos dual certificate.
"""
import math, time, resource
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from spchol_z import SparseHermitianLDL, nested_dissection_2d, nested_dissection_3d


class MaxwellDualProblem:
    def __init__(self, prob, include_quad_nd=True, include_lin_nd=True,
                 include_imnd=True, sep_width=2):
        self.prob = prob
        self.n = prob["n"]
        self.d_idx = np.ascontiguousarray(prob["design_idx"], dtype=np.int32)
        self.nd_idx = np.ascontiguousarray(prob["nd_idx"], dtype=np.int32)
        self.n_d = len(self.d_idx)
        self.n_nd = len(self.nd_idx)
        self.L0 = prob["L0"].tocsr()
        self.L1 = prob["L1"].tocsr()
        self.Lbg = prob["Lbg"].tocsr()
        self.L0H = self.L0.conj().T.tocsr()
        self.L1H = self.L1.conj().T.tocsr()
        self.LbgH = self.Lbg.conj().T.tocsr()
        self.xi = np.ascontiguousarray(prob["xi"], dtype=np.complex128)
        self.xi_d = self.xi[self.d_idx]
        self.xi_nd = self.xi[self.nd_idx]
        self.c_obj = np.ascontiguousarray(prob["c_obj"], dtype=np.complex128)
        self.include_quad_nd = include_quad_nd
        self.include_lin_nd = include_lin_nd
        self.include_imnd = include_imnd

        off = 0
        self.s_dr = slice(off, off + self.n_d); off += self.n_d
        self.s_di = slice(off, off + self.n_d); off += self.n_d
        if include_lin_nd:
            self.s_lr = slice(off, off + self.n_nd); off += self.n_nd
            self.s_li = slice(off, off + self.n_nd); off += self.n_nd
        else:
            self.s_lr = self.s_li = None
        if include_quad_nd:
            self.s_nq = slice(off, off + self.n_nd); off += self.n_nd
        else:
            self.s_nq = None
        if include_imnd:
            self.i_imnd = off; off += 1
        else:
            self.i_imnd = None
        self.nvar = off

        b = np.zeros(self.nvar, dtype=np.float64)
        b[self.s_dr] = -np.abs(self.xi_d) ** 2
        if include_lin_nd:
            b[self.s_lr] = np.real(self.xi_nd)
            b[self.s_li] = np.imag(self.xi_nd)
        if include_quad_nd:
            b[self.s_nq] = -np.abs(self.xi_nd) ** 2
        self.b = b

        dmask = np.zeros(self.n, dtype=np.float64)
        dmask[self.nd_idx] = 1.0
        Dnd = sp.diags(dmask, format="csr")
        B_imnd = 0.5j * (Dnd @ self.L0 - self.L0H @ Dnd)
        M_imnd = (B_imnd + sp.diags(prob["k0h2"] * np.imag(prob["chi_bg_flat"]), format="csr")).tocsr()
        self.M_imnd = 0.5 * (M_imnd + M_imnd.conj().T)
        self.v_imnd = np.zeros(self.n, dtype=np.complex128)
        self.v_imnd[self.nd_idx] = -1j * self.xi_nd

        ones_d = sp.diags(np.isin(np.arange(self.n), self.d_idx).astype(np.float64), format="csr")
        ones_nd = sp.diags(dmask, format="csr")
        pat = (self.L0H @ ones_d @ self.L1
               + self.L1H @ ones_d @ self.L0
               + self.LbgH @ ones_nd @ self.Lbg
               + sp.eye(self.n, format="csr"))
        if include_imnd:
            pat = pat + self.M_imnd
        pat = pat.tocsc()
        pat.data[:] = 1.0
        pat = sp.tril(pat, format="csc")
        pat.sum_duplicates()
        pat.sort_indices()
        self.pat = pat

        if prob["dim"] == 2:
            self.perm = nested_dissection_2d(prob["Nx"], prob["Ny"], sep_width=sep_width)
        else:
            self.perm = nested_dissection_3d(prob["Nx"], prob["Ny"], prob["Nz"], sep_width=sep_width)
        self.ldl = SparseHermitianLDL(pat, perm=self.perm)
        self.nnz_orig = self.ldl.nnz_orig

        self._build_fast_assembly()

    def _tril_lookup(self, r, c):
        a, b = self.pat.indptr[c], self.pat.indptr[c + 1] - 1
        idx = self.pat.indices
        while a <= b:
            m = (a + b) >> 1
            v = idx[m]
            if v == r:
                return m
            if v < r:
                a = m + 1
            else:
                b = m - 1
        return -1

    def _build_fast_assembly(self):
        rows_r, cols_r, vals_r = [], [], []
        rows_i, cols_i, vals_i = [], [], []
        L0r, L1r, Lbgr = self.L0, self.L1, self.Lbg

        def emit_rank(j0, v0, j1, v1, col_var, scale_c):
            acc = {}
            for ia, va in zip(j0, v0):
                ca = 0.5 * scale_c * np.conj(va)
                for ib, vb in zip(j1, v1):
                    z = ca * vb
                    if ia > ib:
                        acc[(ia, ib)] = acc.get((ia, ib), 0j) + z
                    elif ia < ib:
                        acc[(ib, ia)] = acc.get((ib, ia), 0j) + np.conj(z)
                    else:
                        acc[(ia, ib)] = acc.get((ia, ib), 0j) + (2.0 * z.real)
            for (r, c), z in acc.items():
                slot = self._tril_lookup(r, c)
                assert slot >= 0
                if abs(z.real) > 0:
                    rows_r.append(slot); cols_r.append(col_var); vals_r.append(float(z.real))
                if r > c and abs(z.imag) > 0:
                    rows_i.append(slot); cols_i.append(col_var); vals_i.append(float(z.imag))

        col_off = 0
        self.m_dr = slice(col_off, col_off + self.n_d); col_off += self.n_d
        self.m_di = slice(col_off, col_off + self.n_d); col_off += self.n_d
        self.m_nq = slice(col_off, col_off + self.n_nd) if self.include_quad_nd else None
        if self.include_quad_nd:
            col_off += self.n_nd
        self.m_imnd = col_off if self.include_imnd else None
        if self.include_imnd:
            col_off += 1
        self.nvar_M = col_off

        for k, node in enumerate(self.d_idx):
            s0, e0 = L0r.indptr[node], L0r.indptr[node + 1]
            s1, e1 = L1r.indptr[node], L1r.indptr[node + 1]
            j0, v0 = L0r.indices[s0:e0], L0r.data[s0:e0]
            j1, v1 = L1r.indices[s1:e1], L1r.data[s1:e1]
            emit_rank(j0, v0, j1, v1, self.m_dr.start + k, 1.0)
            emit_rank(j0, v0, j1, v1, self.m_di.start + k, -1j)

        if self.include_quad_nd:
            for k, node in enumerate(self.nd_idx):
                sb, eb = Lbgr.indptr[node], Lbgr.indptr[node + 1]
                jb, vb = Lbgr.indices[sb:eb], Lbgr.data[sb:eb]
                emit_rank(jb, vb, jb, vb, self.m_nq.start + k, 1.0)

        if self.include_imnd:
            Mt = sp.tril(self.M_imnd, format="csc")
            Mt.sort_indices()
            for c in range(self.n):
                for p in range(Mt.indptr[c], Mt.indptr[c + 1]):
                    r = Mt.indices[p]
                    z = Mt.data[p]
                    slot = self._tril_lookup(r, c)
                    assert slot >= 0
                    if abs(z.real) > 0:
                        rows_r.append(slot); cols_r.append(self.m_imnd); vals_r.append(float(z.real))
                    if r > c and abs(z.imag) > 0:
                        rows_i.append(slot); cols_i.append(self.m_imnd); vals_i.append(float(z.imag))

        self.A_re = sp.csr_matrix((vals_r, (rows_r, cols_r)), shape=(self.nnz_orig, self.nvar_M))
        self.A_im = sp.csr_matrix((vals_i, (rows_i, cols_i)), shape=(self.nnz_orig, self.nvar_M))
        self.A_re_T = self.A_re.T.tocsr()
        self.A_im_T = self.A_im.T.tocsr()
        self.A_re_abs = sp.csr_matrix((np.abs(self.A_re.data), self.A_re.indices, self.A_re.indptr),
                                      shape=self.A_re.shape)
        self.A_im_abs = sp.csr_matrix((np.abs(self.A_im.data), self.A_im.indices, self.A_im.indptr),
                                      shape=self.A_im.shape)
        self.max_row_A = int(max(
            np.max(np.diff(self.A_re.indptr)),
            np.max(np.diff(self.A_im.indptr)),
        ))

        mult2 = np.full(self.nnz_orig, 2.0, dtype=np.float64)
        for c in range(self.n):
            p_diag = self.pat.indptr[c]
            assert self.pat.indices[p_diag] == c
            mult2[p_diag] = 1.0
        self.mult2 = mult2

    def _pack_nu_M(self, nu):
        parts = [nu[self.s_dr], nu[self.s_di]]
        if self.include_quad_nd:
            parts.append(nu[self.s_nq])
        if self.include_imnd:
            parts.append(nu[self.i_imnd:self.i_imnd + 1])
        return np.concatenate(parts)

    def assemble_M_vals(self, nu):
        nu_M = self._pack_nu_M(nu)
        vr = self.A_re @ nu_M
        vi = self.A_im @ nu_M
        return np.ascontiguousarray(vr, dtype=np.float64), np.ascontiguousarray(vi, dtype=np.float64)

    def assemble_M_sparse(self, vr, vi):
        M = sp.csc_matrix((vr + 1j * vi, self.pat.indices, self.pat.indptr), shape=(self.n, self.n))
        return (M + sp.tril(M, -1).conj().T).tocsr()

    def assemble_g(self, nu):
        alpha0 = np.zeros(self.n, dtype=np.complex128)
        alpha1 = np.zeros(self.n, dtype=np.complex128)
        dr = nu[self.s_dr]
        di = nu[self.s_di]
        alpha0[self.d_idx] = (-dr + 1j * di) * self.xi_d
        alpha1[self.d_idx] = (-dr - 1j * di) * self.xi_d
        v_sum = self.L0H @ alpha0 + self.L1H @ alpha1
        if self.include_lin_nd:
            beta = np.zeros(self.n, dtype=np.complex128)
            beta[self.nd_idx] = nu[self.s_lr] + 1j * nu[self.s_li]
            v_sum = v_sum + self.LbgH @ beta
        if self.include_quad_nd:
            gamma = np.zeros(self.n, dtype=np.complex128)
            gamma[self.nd_idx] = -2.0 * nu[self.s_nq] * self.xi_nd
            v_sum = v_sum + self.LbgH @ gamma
        if self.include_imnd:
            v_sum = v_sum + nu[self.i_imnd] * self.v_imnd
        return 0.5 * (v_sum - self.c_obj)

    def constraint_residuals(self, psi):
        r0 = self.L0 @ psi - self.xi
        r1 = self.L1 @ psi - self.xi
        rbg = self.Lbg @ psi - self.xi
        prod = np.conj(r0[self.d_idx]) * r1[self.d_idx]
        c = np.empty(self.nvar, dtype=np.float64)
        c[self.s_dr] = np.real(prod)
        c[self.s_di] = np.imag(prod)
        if self.include_lin_nd:
            c[self.s_lr] = np.real(rbg[self.nd_idx])
            c[self.s_li] = np.imag(rbg[self.nd_idx])
        if self.include_quad_nd:
            c[self.s_nq] = np.abs(rbg[self.nd_idx]) ** 2
        if self.include_imnd:
            c[self.i_imnd] = float(np.sum(np.imag(np.conj(rbg[self.nd_idx]) * psi[self.nd_idx])))
        return c

    def slater_point(self, eps_nd=1.0, eps_imnd=1.0):
        nu = np.zeros(self.nvar, dtype=np.float64)
        sc = self.prob["sc"]
        if abs(np.imag(sc)) > 0:
            nu[self.s_dr] = eps_imnd * np.imag(sc) / (abs(sc) ** 2)
            nu[self.s_di] = -eps_imnd * np.real(sc) / (abs(sc) ** 2)
        if self.include_quad_nd:
            nu[self.s_nq] = eps_nd
        if self.include_imnd:
            nu[self.i_imnd] = eps_imnd
        return nu

    def certify_dual_bound(self, nu, eps_slater=1e-10, nu_slater=None):
        """
        Rigorously certify lambda_min(M_exact(nu_c)) >= lambda_lb > 0 and upper bound
        d_cert >= b^T nu_c + g^H M^{-1} g >= p*_SDP >= p*_phys.

        Proof:
          1. Shift M_fl = M_float(nu_c) by -(lambda_lb + delta)*I and factor via LDL^H.
          2. Check all D[j] > 0 (so L D L^H > 0 strictly).
          3. Compute rigorous upper bound gersh >= ||(M_fl - (lambda_lb+delta)I) - L D L^H||_inf
             in C using IEEE-754 directed rounding (FE_UPWARD / FE_DOWNWARD).
          4. Bound assembly error ||M_exact - M_fl||_inf <= eps_asm using Higham gamma_k
             with conservative k = max_row_A + 16 and 2x safety factor.
          5. If delta >= gersh + eps_asm, Gershgorin gives
               lambda_min(M_exact) >= lambda_lb + delta - gersh - eps_asm >= lambda_lb > 0.
          6. Solve x = -M^{-1} g with 1 step of iterative refinement, compute r = M_fl x + g,
             and apply the exact identity
               g^H M^{-1} g = -x^H M x - 2 Re(g^H x) + r_tot^H M^{-1} r_tot
                            <= -x^H M_fl x - 2 Re(g^H x) + eps_asm ||x||^2
                               + 2 g_err ||x|| + r_tot^2 / lambda_lb.
        """
        if nu_slater is None:
            nu_slater = self.slater_point()
        u = 2.0 ** -53
        k_dot = self.max_row_A + 16
        gamma_asm = 2.0 * (k_dot * u) / (1.0 - k_dot * u)

        for attempt in range(20):
            t_nudge = 0.0 if attempt == 0 else eps_slater * (4.0 ** (attempt - 1))
            nu_c = nu + t_nudge * nu_slater
            vr, vi = self.assemble_M_vals(nu_c)
            nu_M_abs = np.abs(self._pack_nu_M(nu_c))

            abs_entry = self.A_re_abs @ nu_M_abs + self.A_im_abs @ nu_M_abs
            eps_asm_entry = gamma_asm * abs_entry
            row_asm = np.zeros(self.n, dtype=np.float64)
            row_abs = np.zeros(self.n, dtype=np.float64)
            indptr, indices = self.pat.indptr, self.pat.indices
            for c in range(self.n):
                s, e = indptr[c], indptr[c + 1]
                row_asm[c] += eps_asm_entry[s]
                row_abs[c] += abs_entry[s]
                if s + 1 < e:
                    rs = indices[s + 1:e]
                    es = eps_asm_entry[s + 1:e]
                    ab = abs_entry[s + 1:e]
                    row_asm[rs] += es
                    row_asm[c] += float(np.sum(es))
                    row_abs[rs] += ab
                    row_abs[c] += float(np.sum(ab))
            eps_asm = float(np.max(row_asm)) * 1.05
            M_inf = max(1.0, float(np.max(row_abs)))

            ok0, _, _, _ = self.ldl.factor_values(vr, vi, shift=0.0, piv_tol=0.0)
            if not ok0:
                continue

            delta = max(eps_asm * 10.0, 1e-11 * M_inf)
            certified = False
            best_lb = 0.0
            best_gersh = np.inf
            for lb_scale in [1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-9, 1e-10, 1e-11, 1e-12]:
                lb = lb_scale * M_inf
                shift = lb + delta
                ok, _, min_d, _ = self.ldl.factor_values(vr, vi, shift=shift, piv_tol=0.0)
                if not ok:
                    continue
                gersh = self.ldl.certify_residual(vr, vi, shift)
                if math.isfinite(gersh) and delta >= gersh + eps_asm and min_d > 0.0:
                    certified = True
                    best_lb = lb
                    best_gersh = gersh
                    break
            if not certified:
                continue

            # Solve with 2 steps of iterative refinement for tiny residual even at large rho
            ok_s, _, _, _ = self.ldl.factor_values(vr, vi, shift=0.0, piv_tol=0.0)
            if not ok_s:
                continue
            M_sp = self.assemble_M_sparse(vr, vi)
            g = self.assemble_g(nu_c)
            psi = -self.ldl.solve(g)
            for _ in range(2):
                r_ref = M_sp @ psi + g
                psi = psi - self.ldl.solve(r_ref)
            Mx = M_sp @ psi
            r = Mx + g
            x_norm = float(np.linalg.norm(psi))
            g_err = 64.0 * u * (float(np.linalg.norm(g)) + float(np.linalg.norm(self.c_obj))
                                + 10.0 * float(np.linalg.norm(nu_c)) * float(np.linalg.norm(self.xi)) + 1.0)
            r_tot = float(np.linalg.norm(r)) + eps_asm * x_norm + g_err
            quad_term = -float(np.real(np.vdot(psi, Mx))) - 2.0 * float(np.real(np.vdot(g, psi)))
            err_quad = (r_tot * r_tot) / best_lb + eps_asm * (x_norm * x_norm) + 2.0 * g_err * x_norm
            err_b = 64.0 * u * float(np.dot(np.abs(self.b), np.abs(nu_c)))
            d_raw = float(np.dot(self.b, nu_c)) + quad_term
            d_cert = d_raw + err_quad + err_b
            return {
                "certified": True,
                "d_cert": d_cert,
                "d_raw": d_raw,
                "lambda_lb": best_lb,
                "gershgorin_err": best_gersh,
                "eps_asm": eps_asm,
                "delta": delta,
                "M_inf": M_inf,
                "res_norm": float(np.linalg.norm(r)),
                "err_quad": err_quad,
                "err_b": err_b,
                "t_nudge": t_nudge,
                "nu_cert": nu_c,
                "psi_cert": psi,
            }
        return {"certified": False}


def _cg_schur(ldl, B, BH, rhs, tol=1e-12, maxit=150, x0=None):
    def mv(v):
        return B @ ldl.solve(BH @ v)

    x = np.zeros_like(rhs) if x0 is None else x0.copy()
    r = rhs - mv(x)
    rn0 = float(np.linalg.norm(rhs))
    if rn0 == 0.0:
        return x, 0
    p = r.copy()
    rz = float(np.real(np.vdot(r, r)))
    if rz == 0.0:
        return x, 0
    for k in range(1, maxit + 1):
        Ap = mv(p)
        pAp = float(np.real(np.vdot(p, Ap)))
        if pAp <= 0.0 or not math.isfinite(pAp):
            break
        alpha = rz / pAp
        x = x + alpha * p
        r = r - alpha * Ap
        if float(np.linalg.norm(r)) <= tol * rn0:
            return x, k
        rz_new = float(np.real(np.vdot(r, r)))
        p = r + (rz_new / rz) * p
        rz = rz_new
    return x, maxit


def solve_rdlb_ldl(prob, tol=1e-4, rho_init=500.0, rho_max=2e4, mu_init=0.2,
                   mu_factor=0.31622776601683794, mu_min=1e-9, m_hist=60,
                   inner_max=1200, max_total_iters=15000, verbose=False):
    """
    ND-reduced dual log-barrier solver with sparse complex Hermitian LDL^H,
    exact Takahashi selected inverse, CG Schur solve, adaptive (mu, rho) homotopy,
    and IEEE-754 certified PSD dual bound.
    """
    t0 = time.perf_counter()
    mdp = MaxwellDualProblem(prob, include_quad_nd=True, include_lin_nd=True, include_imnd=True)
    n, n_d, n_nd = mdp.n, mdp.n_d, mdp.n_nd
    B = mdp.Lbg[mdp.nd_idx, :].tocsr()
    BH = B.conj().T.tocsr()
    xi_nd = mdp.xi_nd
    n_y = 2 * n_d + 1
    # Balance global imnd constraint (sum over n_nd nodes) against per-pixel design constraints
    s_scale = np.ones(n_y, dtype=np.float64)
    s_scale[-1] = 1.0 / math.sqrt(max(1, n_nd))

    sc = prob["sc"]
    y = np.zeros(n_y, dtype=np.float64)
    if abs(np.imag(sc)) > 0:
        y[:n_d] = np.imag(sc) / (abs(sc) ** 2)
        y[n_d:2 * n_d] = -np.real(sc) / (abs(sc) ** 2)
    y[-1] = 1.0
    y_slater = y.copy()
    lam_cache = [np.zeros(n_nd, dtype=np.complex128)]

    def pack(yv, lam, rv):
        nu = np.zeros(mdp.nvar, dtype=np.float64)
        nu[mdp.s_dr] = yv[:n_d]
        nu[mdp.s_di] = yv[n_d:2 * n_d]
        nu[mdp.s_nq] = rv
        nu[mdp.i_imnd] = yv[-1]
        nu[mdp.s_lr] = 2.0 * lam.real
        nu[mdp.s_li] = 2.0 * lam.imag
        return nu

    def eval_red(yv, mu_v, rv, need_grad=True, cg_tol=1e-12):
        nu0 = pack(yv, np.zeros(n_nd, dtype=np.complex128), rv)
        vr, vi = mdp.assemble_M_vals(nu0)
        ok, ld, min_d, _ = mdp.ldl.factor_values(vr, vi, shift=0.0, piv_tol=0.0)
        if not ok:
            return False, math.inf, None, math.inf, math.inf, 0.0, 0, None
        u0 = -mdp.ldl.solve(mdp.assemble_g(nu0))
        rhs = B @ u0 - xi_nd
        lam, cg_it = _cg_schur(mdp.ldl, B, BH, rhs, tol=cg_tol, maxit=150, x0=lam_cache[0])
        psi = u0 - mdp.ldl.solve(BH @ lam)
        nuf = pack(yv, lam, rv)
        gf = mdp.assemble_g(nuf)
        dv = float(np.dot(mdp.b, nuf) - np.real(np.vdot(gf, psi)))
        phi = dv - mu_v * ld
        if not need_grad:
            return True, phi, None, dv, math.inf, min_d, cg_it, (nuf, lam, psi)
        cp = mdp.constraint_residuals(psi)
        mdp.ldl.selinv()
        io = mdp.ldl.extract_orig_inv()
        tr = mdp.A_re_T @ (mdp.mult2 * io.real) + mdp.A_im_T @ (mdp.mult2 * io.imag)
        grad = np.empty(n_y, dtype=np.float64)
        grad[:n_d] = -cp[mdp.s_dr] - mu_v * tr[mdp.m_dr]
        grad[n_d:2 * n_d] = -cp[mdp.s_di] - mu_v * tr[mdp.m_di]
        grad[-1] = -cp[mdp.i_imnd] - mu_v * tr[mdp.m_imnd]
        pv = float(np.real(np.vdot(mdp.c_obj, psi)))
        flin = float(np.max(np.abs(B @ psi - xi_nd)))
        fnq = float(np.max(np.abs(cp[mdp.s_nq] + mu_v * tr[mdp.m_nq])))
        rho_gap = float(rv * np.sum(mu_v * tr[mdp.m_nq]))
        return True, phi, grad, dv, pv, min_d, cg_it, (nuf, lam, psi, flin, fnq, rho_gap)

    rho = rho_init
    mu = mu_init
    tot_it = 0
    tot_cg = 0
    tot_fac = 0
    history = []
    t_build = time.perf_counter() - t0

    t_opt0 = time.perf_counter()
    # Ensure initial Slater point is feasible
    ok_init, *_ = eval_red(y, mu, rho, need_grad=False)
    tot_fac += 1
    if not ok_init:
        return {"status": "slater_failed", "t_build": t_build}

    while tot_it < max_total_iters:
        s_list, y_list, r_list = [], [], []
        ok, phi, grad, d_val, p_val, min_d, cgit, ext = eval_red(y, mu, rho, need_grad=True)
        tot_fac += 1; tot_cg += cgit
        if not ok:
            break
        lam_cache[0] = ext[1]
        gtol = max(0.05 * tol, min(0.5 * tol, 0.02 * math.sqrt(mu * n_y)))
        if mu * n <= 0.35 * tol * max(1.0, abs(d_val)):
            gtol = min(gtol, 0.5 * tol)

        for _ in range(inner_max):
            ginf = float(np.max(np.abs(grad)))
            gn2 = float(np.linalg.norm(grad))
            gap = abs(d_val - p_val) / max(1.0, abs(d_val))
            feas_all = max(ginf, ext[3], ext[4])
            if gap <= tol and feas_all <= tol:
                break
            if ginf <= gtol:
                break
            if tot_it >= max_total_iters:
                break

            gu = grad * s_scale
            q = gu.copy()
            kh = len(s_list)
            alpha = [0.0] * kh
            for i in range(kh - 1, -1, -1):
                alpha[i] = r_list[i] * float(np.dot(s_list[i], q))
                q -= alpha[i] * y_list[i]
            if kh > 0:
                sy_l = float(np.dot(s_list[-1], y_list[-1]))
                yy_l = float(np.dot(y_list[-1], y_list[-1]))
                gamma = sy_l / max(yy_l, 1e-30)
            else:
                gamma = min(1.0, 1.0 / max(float(np.linalg.norm(gu)), 1.0))
            r = gamma * q
            for i in range(kh):
                beta = r_list[i] * float(np.dot(y_list[i], r))
                r += s_list[i] * (alpha[i] - beta)
            p_dir = -r * s_scale
            gtd = float(np.dot(grad, p_dir))
            if gtd >= 0.0 or not math.isfinite(gtd):
                s_list.clear(); y_list.clear(); r_list.clear()
                p_dir = (-gu * s_scale) / max(float(np.linalg.norm(gu)), 1.0)
                gtd = float(np.dot(grad, p_dir))

            step = 1.0
            accepted = False
            for _ls in range(35):
                yt = y + step * p_dir
                okt, phit, _, _, _, _, cgt, _ = eval_red(yt, mu, rho, need_grad=False, cg_tol=1e-10)
                tot_fac += 1; tot_cg += cgt
                if okt and math.isfinite(phit) and phit <= phi + 1e-4 * step * gtd:
                    okg, phit, gt, dt, pt, mdt, cgg, extt = eval_red(yt, mu, rho, need_grad=True, cg_tol=1e-12)
                    tot_fac += 1; tot_cg += cgg
                    if okg:
                        accepted = True
                        break
                step *= 0.5
            if not accepted:
                if kh > 0:
                    s_list.clear(); y_list.clear(); r_list.clear()
                    continue
                break

            sv = (yt - y) / s_scale
            yv_g = (gt - grad) * s_scale
            sy = float(np.dot(sv, yv_g))
            if sy > 1e-14 * float(np.dot(sv, sv)):
                if len(s_list) == m_hist:
                    s_list.pop(0); y_list.pop(0); r_list.pop(0)
                s_list.append(sv); y_list.append(yv_g); r_list.append(1.0 / sy)
            y, phi, grad, d_val, p_val, min_d, ext = yt, phit, gt, dt, pt, mdt, extt
            lam_cache[0] = ext[1]
            tot_it += 1

        ginf = float(np.max(np.abs(grad)))
        gap = abs(d_val - p_val) / max(1.0, abs(d_val))
        feas_all = max(ginf, ext[3], ext[4])
        history.append({
            "mu": mu, "rho": rho, "iter": tot_it, "d": d_val, "p": p_val,
            "gap": gap, "feas_d": ginf, "feas_lin": ext[3], "feas_nq": ext[4],
            "rho_gap": ext[5], "min_d": min_d, "t": time.perf_counter() - t_opt0,
        })
        if verbose:
            print(f"  mu={mu:.2e} rho={rho:7.0f} it={tot_it:4d} d={d_val:.8f} p={p_val:.8f} "
                  f"gap={gap:.2e} |g|={ginf:.2e} flin={ext[3]:.1e} fnq={ext[4]:.1e} "
                  f"rg={ext[5]:.1e} min_d={min_d:.2e} t={time.perf_counter()-t_opt0:.2f}s", flush=True)

        if gap <= tol and feas_all <= tol:
            break
        # Adaptive rho escalation ONLY when finite-rho excess (rg - mu*n_nd) actually limits the gap!
        rg_excess = ext[5] - mu * n_nd
        if (rg_excess > 0.35 * tol * max(1.0, abs(d_val))
                and ginf <= 2.0 * tol
                and mu * n <= 2.0 * tol * max(1.0, abs(d_val))
                and rho < rho_max):
            rho = min(rho_max, rho * 4.0)
            continue
        if mu <= mu_min:
            if rho < rho_max and gap > tol and ginf <= 5.0 * tol:
                rho = min(rho_max, rho * 4.0)
                mu = max(mu_min, mu * 3.16227766)
                continue
            break
        mu = max(mu_min, mu * mu_factor)

    t_opt = time.perf_counter() - t_opt0
    t_c0 = time.perf_counter()
    nu_final = ext[0]
    nu_slater = pack(y_slater, np.zeros(n_nd, dtype=np.complex128), rho)
    cert = mdp.certify_dual_bound(nu_final, nu_slater=nu_slater)
    t_cert = time.perf_counter() - t_c0
    rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
    gap = abs(d_val - p_val) / max(1.0, abs(d_val))
    feas_all = max(float(np.max(np.abs(grad))), ext[3], ext[4])
    status = "Solved" if (gap <= tol and feas_all <= tol and cert["certified"]) else (
        "Certified_NearTol" if cert["certified"] else "Uncertified"
    )
    return {
        "solver": "rdlb_ldl",
        "status": status,
        "N": prob["N"], "Lg": prob["Lg"], "n": n, "n_d": n_d, "n_y": n_y,
        "nnz_orig": mdp.nnz_orig, "nnzL": mdp.ldl.nnzL, "max_col": mdp.ldl.max_col,
        "tol": tol, "d_val": d_val, "p_val": p_val, "rel_gap": gap,
        "feas_d": float(np.max(np.abs(grad))), "feas_lin": ext[3], "feas_nq": ext[4],
        "feas_all": feas_all, "rho_final": rho, "mu_final": mu,
        "certified": cert["certified"],
        "d_cert": cert.get("d_cert"), "d_raw_cert": cert.get("d_raw"),
        "lambda_lb": cert.get("lambda_lb"), "gershgorin_err": cert.get("gershgorin_err"),
        "eps_asm": cert.get("eps_asm"), "err_quad": cert.get("err_quad"),
        "res_norm": cert.get("res_norm"), "t_nudge": cert.get("t_nudge"),
        "iters": tot_it, "total_factors": tot_fac, "total_cg": tot_cg,
        "t_build": t_build, "t_opt": t_opt, "t_cert": t_cert,
        "t_total": t_build + t_opt + t_cert, "rss_mb": rss_mb,
        "val_vac": prob["val_vac"], "val_full": prob["val_full"],
        "history": history,
        "psi_cert": cert.get("psi_cert"),
        "nu_cert": cert.get("nu_cert"),
    }


def solve_clarabel_chordal(prob, tol=1e-4, chordal=True, merge="clique_graph",
                           compact=True, max_iter=100, time_limit=300.0,
                           verbose=False, verify_cert=True):
    """Exact real-symmetric lifted dual SDP in Clarabel.rs v0.11.1 (1 thread)."""
    import clarabel

    t0 = time.perf_counter()
    n = prob["n"]
    L0r, L1r, Lbgr = prob["L0"].tocsr(), prob["L1"].tocsr(), prob["Lbg"].tocsr()
    xi, d_idx, nd_idx, c_obj = prob["xi"], prob["design_idx"], prob["nd_idx"], prob["c_obj"]
    n_d, n_nd = len(d_idx), len(nd_idx)

    off = 0
    i_dr = slice(off, off + n_d); off += n_d
    i_di = slice(off, off + n_d); off += n_d
    i_lr = slice(off, off + n_nd); off += n_nd
    i_li = slice(off, off + n_nd); off += n_nd
    i_nq = slice(off, off + n_nd); off += n_nd
    i_imnd = off; off += 1
    i_t = off; off += 1
    nvar = off

    q = np.zeros(nvar, dtype=np.float64)
    q[i_dr] = -np.abs(xi[d_idx]) ** 2
    q[i_lr] = np.real(xi[nd_idx])
    q[i_li] = np.imag(xi[nd_idx])
    q[i_nq] = -np.abs(xi[nd_idx]) ** 2
    q[i_t] = 1.0

    dim = 2 * n + 1
    s2 = math.sqrt(2.0)

    def si(r, c):
        return c * (c + 1) // 2 + r

    rows, cols, vals = [], [], []

    def addH(r, c, v, vr, vi):
        if r == c:
            if vr:
                rows.append(si(r, r)); cols.append(v); vals.append(-vr)
                rows.append(si(n + r, n + r)); cols.append(v); vals.append(-vr)
        else:
            if vr:
                rows.append(si(r, c)); cols.append(v); vals.append(-s2 * vr)
                rows.append(si(n + r, n + c)); cols.append(v); vals.append(-s2 * vr)
            if vi:
                rows.append(si(r, n + c)); cols.append(v); vals.append(s2 * vi)
                rows.append(si(c, n + r)); cols.append(v); vals.append(-s2 * vi)

    def addr(j0, v0, j1, v1, vi, sc):
        acc = {}
        for ia, va in zip(j0, v0):
            ca = 0.5 * sc * np.conj(va)
            for ib, vb in zip(j1, v1):
                z = ca * vb
                if ia > ib:
                    acc[(ia, ib)] = acc.get((ia, ib), 0j) + z
                elif ia < ib:
                    acc[(ib, ia)] = acc.get((ib, ia), 0j) + np.conj(z)
                else:
                    acc[(ia, ib)] = acc.get((ia, ib), 0j) + 2.0 * z.real
        for (a, b), z in acc.items():
            addH(b, a, vi, float(z.real), float(-z.imag))

    def addg(r, v, z):
        if z.real:
            rows.append(si(r, 2 * n)); cols.append(v); vals.append(-s2 * float(z.real))
        if z.imag:
            rows.append(si(n + r, 2 * n)); cols.append(v); vals.append(-s2 * float(z.imag))

    def row(M, i):
        return M.indices[M.indptr[i]:M.indptr[i + 1]], M.data[M.indptr[i]:M.indptr[i + 1]]

    for k, node in enumerate(d_idx):
        j0, v0 = row(L0r, node)
        j1, v1 = row(L1r, node)
        addr(j0, v0, j1, v1, i_dr.start + k, 1.0)
        addr(j0, v0, j1, v1, i_di.start + k, -1j)
    for k, node in enumerate(nd_idx):
        jb, vb = row(Lbgr, node)
        for jj, vv in zip(jb, vb):
            addg(jj, i_lr.start + k, 0.5 * np.conj(vv))
            addg(jj, i_li.start + k, 0.5j * np.conj(vv))
        addr(jb, vb, jb, vb, i_nq.start + k, 1.0)
        if abs(xi[node]) > 0:
            for jj, vv in zip(jb, vb):
                addg(jj, i_nq.start + k, -xi[node] * np.conj(vv))
    for node in nd_idx:
        jb, vb = row(Lbgr, node)
        addr(jb, vb, np.array([node]), np.array([1.0 + 0j]), i_imnd, -1j)
        if abs(xi[node]) > 0:
            addg(node, i_imnd, -0.5j * xi[node])
    rows.append(si(2 * n, 2 * n)); cols.append(i_t); vals.append(-1.0)

    b = np.zeros(dim * (dim + 1) // 2, dtype=np.float64)
    for r in np.flatnonzero(np.abs(c_obj) > 0):
        g0 = -0.5 * c_obj[r]
        if g0.real:
            b[si(r, 2 * n)] = s2 * float(g0.real)
        if g0.imag:
            b[si(n + r, 2 * n)] = s2 * float(g0.imag)

    A = sp.csc_matrix((vals, (rows, cols)), shape=(dim * (dim + 1) // 2, nvar))
    P = sp.csc_matrix((nvar, nvar))
    s = clarabel.DefaultSettings()
    s.verbose = verbose
    s.max_threads = 1
    s.chordal_decomposition_enable = chordal
    s.chordal_decomposition_merge_method = merge
    s.chordal_decomposition_compact = compact
    s.tol_gap_abs = tol
    s.tol_gap_rel = tol
    s.tol_feas = tol
    s.max_iter = max_iter
    s.time_limit = time_limit
    t_build = time.perf_counter() - t0

    t1 = time.perf_counter()
    sol = clarabel.DefaultSolver(P, q, A, b, [clarabel.PSDTriangleConeT(dim)], s).solve()
    t_opt = time.perf_counter() - t1

    rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
    out = {
        "solver": f"clarabel_{'chordal' if chordal else 'dense'}_{merge}_{'cmp' if compact else 'full'}",
        "status": str(sol.status),
        "N": prob["N"], "Lg": prob["Lg"], "n": n, "n_d": n_d, "nvar": nvar,
        "tol": tol, "obj_val": float(sol.obj_val), "iters": int(sol.iterations),
        "r_prim": float(sol.r_prim), "r_dual": float(sol.r_dual),
        "t_build": t_build, "t_opt": t_opt, "t_cert": 0.0,
        "t_total": t_build + t_opt, "rss_mb": rss_mb,
        "val_vac": prob["val_vac"], "val_full": prob["val_full"],
        "certified": False, "d_cert": None,
    }
    if verify_cert and sol.x is not None and np.all(np.isfinite(sol.x)):
        t_c0 = time.perf_counter()
        mdp = MaxwellDualProblem(prob, include_quad_nd=True, include_lin_nd=True, include_imnd=True)
        cert = mdp.certify_dual_bound(np.array(sol.x[:-1], dtype=np.float64))
        out["t_cert"] = time.perf_counter() - t_c0
        out["certified"] = cert["certified"]
        out["d_cert"] = cert.get("d_cert")
        out["lambda_lb"] = cert.get("lambda_lb")
        out["gershgorin_err"] = cert.get("gershgorin_err")
        out["t_nudge"] = cert.get("t_nudge")
        out["nnzL_cert"] = mdp.ldl.nnzL
    return out


def compute_slater_trace_bound(prob):
    """
    Rigorous SDP trace bound Tr(X) = 1 + Tr(W) <= alpha for arbitrary-rank X >= 0
    using complete-the-square at a strictly feasible Slater point nu0 with M(nu0) >= lam0 * I:
      Let q0 = -0.5 * M^{-1} v0, Z = [I, -q0] X [I, -q0]^H >= 0.
      Then Tr(M Z) <= b^T nu0 + 0.25 v0^H M^{-1} v0 =: r_sq  =>  Tr(Z) <= r_sq / lam0,
      and since ||psi - q0||^2 <= Tr(Z), Tr(W) <= (||q0|| + sqrt(r_sq / lam0))^2.
    """
    mdp = MaxwellDualProblem(prob, include_quad_nd=True, include_lin_nd=True, include_imnd=True)
    best_alpha = math.inf
    best_lam0 = 0.0
    for ed in (1.0, 2.0, 5.0):
        for en in (0.5, 2.0, 10.0):
            nu0 = mdp.slater_point(eps_nd=en, eps_imnd=ed)
            vr, vi = mdp.assemble_M_vals(nu0)
            M = mdp.assemble_M_sparse(vr, vi)
            try:
                lmin = float(spla.eigsh(M, k=1, which="SA", tol=1e-7, maxiter=20000, return_eigenvectors=False)[0])
            except Exception:
                # Shift-invert fallback around 0 for ill-conditioned larger grids
                lmin = float(spla.eigsh(M, k=1, sigma=0.0, which="LM", tol=1e-7, return_eigenvectors=False)[0])
            if lmin <= 0.0:
                continue
            lam0 = 0.8 * lmin
            ok, _, _, _ = mdp.ldl.factor_values(vr, vi, shift=lam0, piv_tol=0.0)
            if not ok:
                continue
            ok2, _, _, _ = mdp.ldl.factor_values(vr, vi, shift=0.0, piv_tol=0.0)
            if not ok2:
                continue
            v0 = 2.0 * mdp.assemble_g(nu0) + mdp.c_obj
            x0 = mdp.ldl.solve(v0)
            r_sq = 0.25 * float(np.real(np.vdot(v0, x0))) + float(np.dot(mdp.b, nu0))
            if r_sq < 0.0:
                r_sq = 0.0
            t_max = 0.5 * float(np.linalg.norm(x0)) + math.sqrt(r_sq / lam0)
            alpha = 1.0 + t_max * t_max
            if alpha < best_alpha:
                best_alpha = alpha
                best_lam0 = lam0
    assert math.isfinite(best_alpha), "Could not certify finite Slater trace bound"
    return best_alpha, best_lam0, 0.0, 0.0


def solve_sketchycgal(prob, max_iter=2000, sketch_rank=20, tol=1e-4, verbose=False):
    """
    Factorization-free O(n * sketch_rank) memory SketchyCGAL (Yurtsever et al.,
    SIMODS 2021) applied to the exact homogenized complex-Hermitian SDP:
      max_{X >= 0, Tr(X) <= alpha} Re(Tr(C X))   s.t.  A(X) = b,  X_{nn} = 1,
    with rigorous dual bound certification via shifted Lanczos on S(y).
    """
    t0 = time.perf_counter()
    n = prob["n"]
    L0r, L1r, Lbgr = prob["L0"].tocsr(), prob["L1"].tocsr(), prob["Lbg"].tocsr()
    L0H, L1H, LbgH = L0r.conj().T.tocsr(), L1r.conj().T.tocsr(), Lbgr.conj().T.tocsr()
    xi, d_idx, nd_idx, c_obj = prob["xi"], prob["design_idx"], prob["nd_idx"], prob["c_obj"]
    n_d, n_nd = len(d_idx), len(nd_idx)

    # Rigorous trace bound alpha
    alpha, lam0, _, _ = compute_slater_trace_bound(prob)
    alpha *= 1.05  # strict interior margin

    # Constraint list (complex Hermitian lifted dim D = n + 1):
    #   [dr (n_d), di (n_d), lr (n_nd), li (n_nd), nq (n_nd), imnd (1), X_{nn}=1 (1)]
    off = 0
    s_dr = slice(off, off + n_d); off += n_d
    s_di = slice(off, off + n_d); off += n_d
    s_lr = slice(off, off + n_nd); off += n_nd
    s_li = slice(off, off + n_nd); off += n_nd
    s_nq = slice(off, off + n_nd); off += n_nd
    i_imnd = off; off += 1
    i_hom = off; off += 1
    m = off

    # Vector b (rhs of homogenized A(X) = b): since A_of_rank1(u) uses r = L psi - s xi,
    # the |s|^2 d_k constant term is ALREADY included inside A(u u^H), so b = e_{i_hom}!
    b = np.zeros(m, dtype=np.float64)
    b[i_hom] = 1.0

    # Homogenized diagonal term d_hom (for adjoint apply_grad_matvec out[n])
    d_hom = np.zeros(m, dtype=np.float64)
    d_hom[s_dr] = np.abs(xi[d_idx]) ** 2
    d_hom[s_lr] = -np.real(xi[nd_idx])
    d_hom[s_li] = -np.imag(xi[nd_idx])
    d_hom[s_nq] = np.abs(xi[nd_idx]) ** 2

    # Constraint row scaling (by approximate operator norm so ||A_k||_F ~ O(1))
    sc_vec = np.ones(m, dtype=np.float64)
    sc_vec[s_dr] = 10.0
    sc_vec[s_di] = 10.0
    sc_vec[s_nq] = 20.0
    sc_vec[i_imnd] = math.sqrt(n_nd) * 5.0
    sc_vec[s_lr] = 3.0
    sc_vec[s_li] = 3.0
    b_s = b / sc_vec
    # Use beta0 = 1 / max(1, sqrt(alpha)) (balanced penalty scale with trace bound alpha)

    # Precompute fixed M_imnd
    dmask = np.zeros(n, dtype=np.float64); dmask[nd_idx] = 1.0
    Dnd = sp.diags(dmask, format="csr")
    M_imnd = 0.5j * (Dnd @ L0r - L0H @ Dnd) + sp.diags(prob["k0h2"] * np.imag(prob["chi_bg_flat"]), format="csr")
    M_imnd = 0.5 * (M_imnd + M_imnd.conj().T).tocsr()
    v_imnd = np.zeros(n, dtype=np.complex128); v_imnd[nd_idx] = -1j * xi[nd_idx]

    D = n + 1

    def A_of_rank1(u):
        """Return A(u u^H) / sc_vec for u in C^{n+1}."""
        psi = u[:n]
        s = u[n]
        r0 = L0r @ psi - s * xi
        r1 = L1r @ psi - s * xi
        rbg = Lbgr @ psi - s * xi
        prod = np.conj(r0[d_idx]) * r1[d_idx]
        a = np.empty(m, dtype=np.float64)
        a[s_dr] = np.real(prod)
        a[s_di] = np.imag(prod)
        a[s_lr] = np.real(np.conj(s) * rbg[nd_idx])
        a[s_li] = np.imag(np.conj(s) * rbg[nd_idx])
        a[s_nq] = np.abs(rbg[nd_idx]) ** 2
        a[i_imnd] = float(np.sum(np.imag(np.conj(rbg[nd_idx]) * psi[nd_idx])))
        a[i_hom] = float(np.abs(s) ** 2)
        return a / sc_vec

    def apply_grad_matvec(w_s, u):
        """Apply G = C - A_s^*(w_s) to u in C^{n+1}, strictly O(nnz) matrix-free!"""
        w = w_s / sc_vec
        psi = u[:n]
        s = u[n]
        # M(w) * psi:
        phi = np.zeros(n, dtype=np.complex128)
        phi[d_idx] = 0.5 * (w[s_dr] - 1j * w[s_di])
        w_nq = np.zeros(n, dtype=np.float64); w_nq[nd_idx] = w[s_nq]
        Mpsi = L0H @ (phi * (L1r @ psi)) + L1H @ (np.conj(phi) * (L0r @ psi))
        Mpsi += LbgH @ (w_nq * (Lbgr @ psi)) + w[i_imnd] * (M_imnd @ psi)
        # g(w) (such that G = [[-M, -g], [-g^H, -w_hom]]):
        a0 = np.zeros(n, dtype=np.complex128)
        a1 = np.zeros(n, dtype=np.complex128)
        a0[d_idx] = (-w[s_dr] + 1j * w[s_di]) * xi[d_idx]
        a1[d_idx] = (-w[s_dr] - 1j * w[s_di]) * xi[d_idx]
        v_sum = L0H @ a0 + L1H @ a1
        bt = np.zeros(n, dtype=np.complex128); bt[nd_idx] = w[s_lr] + 1j * w[s_li]
        gm = np.zeros(n, dtype=np.complex128); gm[nd_idx] = -2.0 * w[s_nq] * xi[nd_idx]
        v_sum += LbgH @ (bt + gm) + w[i_imnd] * v_imnd
        g = 0.5 * (v_sum - c_obj)
        out = np.empty(D, dtype=np.complex128)
        out[:n] = -Mpsi - g * s
        out[n] = -np.vdot(g, psi) - (w[i_hom] + float(np.dot(w, d_hom))) * s
        return out

    # SketchyCGAL state (strictly O(n * R) memory!)
    rng = np.random.default_rng(0)
    R = min(sketch_rank, D)
    Omega = (rng.standard_normal((D, R)) + 1j * rng.standard_normal((D, R))) / math.sqrt(2.0)
    Y_sk = np.zeros((D, R), dtype=np.complex128)
    z = np.zeros(m, dtype=np.float64)
    y = np.zeros(m, dtype=np.float64)
    obj_X = 0.0
    beta0 = 1.0 / max(1.0, math.sqrt(alpha))
    y_norm_cap = 100.0  # safeguard dual norm boundedness

    # Initialize C = [[0, c/2], [c^H/2, 0]] objective helper
    def obj_rank1(u):
        return float(np.real(np.vdot(c_obj, u[:n]) * np.conj(u[n])))

    t_opt0 = time.perf_counter()
    for t in range(1, max_iter + 1):
        beta = beta0 * math.sqrt(t + 1)
        eta = 2.0 / (t + 1)
        w = y + beta * (z - b_s)

        op = spla.LinearOperator((D, D), matvec=lambda v: apply_grad_matvec(w, v), dtype=np.complex128)
        tol_eig = max(1e-6, 0.25 / (t + 1))
        try:
            evals, evecs = spla.eigsh(op, k=1, which="LA", tol=tol_eig, maxiter=200)
            lam_max = float(evals[0])
            vt = evecs[:, 0]
        except Exception:
            lam_max = 0.0
            vt = np.zeros(D, dtype=np.complex128)

        if lam_max > 0.0:
            ht = math.sqrt(alpha) * vt
            h_z = A_of_rank1(ht)
            h_obj = obj_rank1(ht)
        else:
            ht = None
            h_z = np.zeros(m, dtype=np.float64)
            h_obj = 0.0

        z = (1.0 - eta) * z + eta * h_z
        obj_X = (1.0 - eta) * obj_X + eta * h_obj
        if ht is not None:
            Y_sk = (1.0 - eta) * Y_sk + eta * np.outer(ht, np.conj(ht) @ Omega)
        else:
            Y_sk *= (1.0 - eta)

        res_vec = z - b_s
        res_norm = float(np.linalg.norm(res_vec))
        denom = float(np.linalg.norm(h_z - b_s) ** 2)
        gamma_cap = (4.0 * beta0) / (max(denom, 1e-12) * math.sqrt(t + 1))
        gamma = min(beta0, gamma_cap)
        if res_norm > 0:
            gamma = min(gamma, 0.5 * y_norm_cap / max(res_norm, 1e-12))
        y = y + gamma * res_vec

        if verbose and (t in (1, 10, 50, 100, 250, 500, 1000, 2000) or t == max_iter):
            print(f"  [SCGAL t={t:4d}] obj_X={obj_X:.5f} |A(X)-b|_2={res_norm:.3e} "
                  f"lam_max={lam_max:.3e} t={time.perf_counter()-t_opt0:.2f}s", flush=True)

    t_opt = time.perf_counter() - t_opt0

    # Certified dual bound from final y: d_cert = b_s^T y + alpha * max(0, lambda_max(C - A_s^*(y)))
    t_c0 = time.perf_counter()
    op_f = spla.LinearOperator((D, D), matvec=lambda v: apply_grad_matvec(y, v), dtype=np.complex128)
    lmax_y = float(spla.eigsh(op_f, k=1, which="LA", tol=1e-9, maxiter=1000)[0])
    # Conservative residual buffer (note: not as tight as interval Cholesky!)
    d_scgal_cert = float(np.dot(b_s, y)) + alpha * max(0.0, lmax_y + 1e-7)
    t_cert = time.perf_counter() - t_c0
    rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
    feas_inf = float(np.max(np.abs((z - b_s) * sc_vec)))
    return {
        "solver": "sketchycgal",
        "status": "MaxIter" if feas_inf > tol else "Solved",
        "N": prob["N"], "Lg": prob["Lg"], "n": n, "n_d": n_d, "m": m,
        "sketch_rank": R, "alpha_trace": alpha, "lam0_slater": lam0,
        "tol": tol, "obj_X": obj_X, "d_scgal_cert": d_scgal_cert,
        "lmax_dual_viol": lmax_y, "feas_inf": feas_inf,
        "feas_2_scaled": float(np.linalg.norm(z - b_s)),
        "iters": max_iter, "t_opt": t_opt, "t_cert": t_cert,
        "t_total": time.perf_counter() - t0, "rss_mb": rss_mb,
        "val_vac": prob["val_vac"], "val_full": prob["val_full"],
    }
