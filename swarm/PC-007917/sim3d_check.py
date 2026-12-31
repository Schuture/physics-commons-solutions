"""
Standalone 3D Lees-Edwards overdamped frictional soft-sphere suspension check
for PC-007917 (verifying the Sec. 2.1 resistance-matrix split and Theorems 2 & 4 directly in 3D).

Simple shear: v_x^inf = gdot * y, v_y^inf = v_z^inf = 0, omega^inf = (0, 0, -0.5 * gdot).
6 DOFs per particle: (ux, uy, uz, wx, wy, wz).
Pairwise lubrication (normal squeeze + tangential shear/rotation) + Hookean normal
+ 3D Cundall-Strack tangential spring (parallel-transported via tangent-plane projection).
"""
import time
import json
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve


def le_wrap_3d(pos, L, gamma):
    my = np.floor(pos[:, 1] / L)
    pos[:, 1] -= my * L
    pos[:, 0] -= my * gamma * L
    pos[:, 0] = np.mod(pos[:, 0], L)
    pos[:, 2] = np.mod(pos[:, 2], L)
    return pos


def build_pairs_3d(pos, a, L, gamma, r_skin):
    d = pos[None, :, :] - pos[:, None, :]
    my = np.rint(d[:, :, 1] / L)
    d[:, :, 1] -= my * L
    d[:, :, 0] -= my * gamma * L
    d[:, :, 0] -= np.rint(d[:, :, 0] / L) * L
    d[:, :, 2] -= np.rint(d[:, :, 2] / L) * L
    r2 = np.sum(d * d, axis=2)
    rc = (a[:, None] + a[None, :]) + r_skin
    mask = np.triu(r2 < rc * rc, k=1)
    ii, jj = np.where(mask)
    return ii, jj, d[ii, jj], np.sqrt(r2[ii, jj])


class Suspension3D:
    def __init__(self, N=64, phi=0.58, mu=0.5, k_n=1000.0, k_t_ratio=2.0/7.0,
                 eta0=1.0, delta_r=1e-2, h_cut=0.5, seed=42, ratio=1.4):
        self.N = N
        self.phi = phi
        self.mu = mu
        self.k_n = k_n
        self.k_t = k_t_ratio * k_n
        self.eta0 = eta0
        self.delta_r = delta_r
        self.h_cut = h_cut
        rng = np.random.default_rng(seed)
        a = np.ones(N)
        a[N // 2:] = ratio
        rng.shuffle(a)
        self.a = a
        self.a_mean = float(np.mean(a))
        vp = float(np.sum((4.0 / 3.0) * np.pi * (a ** 3)))
        self.V = vp / phi
        self.L = self.V ** (1.0 / 3.0)
        self.gamma = 0.0
        self.eta_bg = eta0 * (1.0 + 2.5 * phi)
        self.d_t = 6.0 * np.pi * eta0 * a
        self.d_r = 8.0 * np.pi * eta0 * (a ** 3)
        self._idx_d = np.arange(6 * N, dtype=np.int32)
        vd = np.empty(6 * N)
        for c in range(3):
            vd[c::6] = self.d_t
            vd[3 + c::6] = self.d_r
        self._val_d = vd
        self.pos = rng.uniform(0.0, self.L, (N, 3))
        self.xi = {}
        self.last_sliding = {}
        self.relax_initial(350)

    def clone(self):
        p = Suspension3D.__new__(Suspension3D)
        p.__dict__.update(self.__dict__)
        p.pos = self.pos.copy()
        p.xi = {k: v.copy() for k, v in self.xi.items()}
        p.last_sliding = dict(self.last_sliding)
        return p

    def copy_state(self):
        return {
            'pos': self.pos.copy(), 'gamma': float(self.gamma),
            'xi': {k: v.copy() for k, v in self.xi.items()},
            'last_sliding': dict(self.last_sliding),
        }

    def set_state(self, st):
        self.pos = st['pos'].copy()
        self.gamma = float(st['gamma'])
        self.xi = {k: v.copy() for k, v in st['xi'].items()}
        self.last_sliding = dict(st['last_sliding'])

    def relax_initial(self, n_steps=350):
        for _ in range(n_steps):
            ii, jj, rv, r = build_pairs_3d(self.pos, self.a, self.L, self.gamma, 0.05)
            delta = (self.a[ii] + self.a[jj]) - r
            act = delta > 0.0
            if not np.any(act):
                break
            ii, jj, rv, r, delta = ii[act], jj[act], rv[act], r[act], delta[act]
            n = rv / np.maximum(r[:, None], 1e-6)
            fn = self.k_n * delta
            f = np.zeros((self.N, 3))
            np.add.at(f, jj, fn[:, None] * n)
            np.add.at(f, ii, -fn[:, None] * n)
            v = f / self.d_t[:, None]
            spd = float(np.max(np.linalg.norm(v, axis=1)))
            dt = min(0.08 * self.a_mean / (spd + 1e-30), 0.1 / (self.k_n / (6.0 * np.pi * self.eta0) + 1e-30))
            self.pos += v * dt
            self.pos = le_wrap_3d(self.pos, self.L, self.gamma)

    def _pair_geom_lub(self):
        hcut = self.h_cut * self.a_mean
        ii, jj, rv, r = build_pairs_3d(self.pos, self.a, self.L, self.gamma, hcut + 0.05 * self.a_mean)
        ai, aj = self.a[ii], self.a[jj]
        h = r - (ai + aj)
        a_star = (ai * aj) / (ai + aj)
        a_bar = 2.0 * a_star
        dr = self.delta_r * self.a_mean
        h_eff = np.maximum(h, 0.0) + dr
        h_max = hcut + dr
        act_l = h < hcut
        Rn = np.zeros_like(h); Rt = np.zeros_like(h)
        Rn[act_l] = 6.0 * np.pi * self.eta0 * (a_star[act_l] ** 2) * (1.0 / h_eff[act_l] - 1.0 / h_max)
        Rt[act_l] = np.pi * self.eta0 * a_bar[act_l] * np.log(h_max / h_eff[act_l])
        nz = (Rn > 0.0) | (Rt > 0.0) | (h < 0.0)
        ii, jj, rv, r, h, Rn, Rt = ii[nz], jj[nz], rv[nz], r[nz], h[nz], Rn[nz], Rt[nz]
        ai, aj = self.a[ii], self.a[jj]
        n = rv / r[:, None]
        li = ai * r / (ai + aj)
        lj = aj * r / (ai + aj)
        e_vec = np.zeros_like(n)
        e_vec[:, 0] = 0.5 * rv[:, 1]
        e_vec[:, 1] = 0.5 * rv[:, 0]
        en = np.sum(e_vec * n, axis=1)
        et_vec = e_vec - en[:, None] * n
        return ii, jj, rv, r, -h, n, li, lj, en, et_vec, Rn, Rt

    def _pair_operators(self, n, li, lj):
        K = len(n)
        nx, ny, nz = n[:, 0], n[:, 1], n[:, 2]
        cn = np.zeros((K, 12))
        cn[:, 0:3] = -n
        cn[:, 6:9] = n
        Ct = np.zeros((K, 3, 12))
        P = np.eye(3)[None, :, :] - n[:, :, None] * n[:, None, :]
        Ct[:, :, 0:3] = -P
        Ct[:, :, 6:9] = P
        skew = np.zeros((K, 3, 3))
        skew[:, 0, 1] = -nz; skew[:, 0, 2] = ny
        skew[:, 1, 0] = nz;  skew[:, 1, 2] = -nx
        skew[:, 2, 0] = -ny; skew[:, 2, 1] = nx
        Ct[:, :, 3:6] = li[:, None, None] * skew
        Ct[:, :, 9:12] = lj[:, None, None] * skew
        return cn, Ct

    def _assemble_mat(self, ii, jj, cn, Ct, Rn, Rt):
        K = len(ii)
        if K == 0:
            return sparse.csc_matrix((self._val_d, (self._idx_d, self._idx_d)), shape=(6 * self.N, 6 * self.N))
        dofs = np.empty((K, 12), dtype=np.int32)
        for c in range(6):
            dofs[:, c] = 6 * ii + c
            dofs[:, 6 + c] = 6 * jj + c
        mat = (Rn[:, None, None] * (cn[:, :, None] * cn[:, None, :]) +
               Rt[:, None, None] * np.einsum('kai,kaj->kij', Ct, Ct))
        rows = np.broadcast_to(dofs[:, :, None], (K, 12, 12)).ravel()
        cols = np.broadcast_to(dofs[:, None, :], (K, 12, 12)).ravel()
        return sparse.csc_matrix((np.concatenate([self._val_d, mat.ravel()]),
                                  (np.concatenate([self._idx_d, rows]),
                                   np.concatenate([self._idx_d, cols]))),
                                 shape=(6 * self.N, 6 * self.N))

    def _project_xi(self, key, n_vec):
        xi = self.xi.get(key)
        if xi is None:
            return np.zeros(3)
        return xi - float(np.dot(xi, n_vec)) * n_vec

    def solve_instantaneous(self, gdot, return_details=False):
        ii, jj, rv, r, delta, n, li, lj, en, et_vec, Rn, Rt = self._pair_geom_lub()
        K = len(ii)
        cn, Ct = self._pair_operators(n, li, lj)
        act = delta > 0.0
        n_contacts = int(np.sum(act))
        F_C = np.zeros(6 * self.N)
        fn = np.zeros(K); ft_vec = np.zeros((K, 3))
        if n_contacts > 0:
            for idx in np.where(act)[0]:
                i, j = int(ii[idx]), int(jj[idx])
                fn_v = self.k_n * delta[idx]
                xi_v = self._project_xi((i, j), n[idx])
                ft_v = self.k_t * xi_v
                ftn = float(np.linalg.norm(ft_v))
                if ftn > self.mu * fn_v and ftn > 0.0:
                    ft_v = ft_v * (self.mu * fn_v / ftn)
                fn[idx] = fn_v; ft_vec[idx] = ft_v
                fc_loc = fn_v * cn[idx] - Ct[idx].T @ ft_v
                for c in range(6):
                    F_C[6 * i + c] += fc_loc[c]
                    F_C[6 * j + c] += fc_loc[6 + c]

        R_UU = self._assemble_mat(ii, jj, cn, Ct, Rn, Rt)
        R_UE = np.zeros(6 * self.N)
        if K > 0:
            rhs_loc = -(Rn * en)[:, None] * cn - np.einsum('k,ka,kai->ki', Rt, et_vec, Ct)
            for c in range(6):
                np.add.at(R_UE, 6 * ii + c, rhs_loc[:, c])
                np.add.at(R_UE, 6 * jj + c, rhs_loc[:, 6 + c])

        u = spsolve(R_UU, R_UE * gdot + F_C)
        sH = self.eta_bg * gdot
        P_H = self.eta_bg * gdot * gdot + float(np.sum(self._val_d * u * u)) / self.V
        if K > 0:
            u_pair = np.empty((K, 12))
            for c in range(6):
                u_pair[:, c] = u[6 * ii + c]
                u_pair[:, 6 + c] = u[6 * jj + c]
            vn = np.sum(cn * u_pair, axis=1) + en * gdot
            vt = np.einsum('kai,ki->ka', Ct, u_pair) + et_vec * gdot
            sH += float(np.sum(Rn * vn * en + Rt * np.sum(vt * et_vec, axis=1))) / self.V
            P_H += float(np.sum(Rn * vn * vn + Rt * np.sum(vt * vt, axis=1))) / self.V
        else:
            vn = np.zeros(0); vt = np.zeros((0, 3))

        sCn = sStk = sSld = dU = P_sl = 0.0
        n_slide = 0
        sl_mask = np.zeros(K, dtype=bool)
        if n_contacts > 0:
            for idx in np.where(act)[0]:
                sCn += (-en[idx] * fn[idx]) / self.V
                dU += (-fn[idx] * vn[idx]) / self.V
                ft_v = ft_vec[idx]; vt_v = vt[idx]
                ftn = float(np.linalg.norm(ft_v))
                st_c = float(np.dot(et_vec[idx], ft_v)) / self.V
                if self.mu * fn[idx] > 0.0 and ftn >= self.mu * fn[idx] * (1.0 - 1e-10):
                    ft_hat = ft_v / ftn
                    dxi_el_par = self.mu * self.k_n * (-vn[idx]) / self.k_t
                    v_slip = vt_v - dxi_el_par * ft_hat
                    if float(np.dot(ft_v, v_slip)) > 0.0:
                        sl_mask[idx] = True
                        n_slide += 1
                        sSld += st_c
                        P_sl += float(np.dot(ft_v, v_slip)) / self.V
                        dU += float(np.dot(ft_v, dxi_el_par * ft_hat)) / self.V
                        continue
                sStk += st_c
                dU += float(np.dot(ft_v, vt_v)) / self.V

        sC = sCn + sStk + sSld
        sTot = sH + sC
        res = {
            'sigma': sTot, 'sigma_H': sH, 'sigma_C': sC,
            'sigma_C_n': sCn, 'sigma_C_t_stick': sStk, 'sigma_C_t_slide': sSld,
            'P_H': P_H, 'P_slide': P_sl, 'dU_el': dU,
            'n_contacts': n_contacts, 'n_slide': n_slide,
            'power_res': abs(sTot * gdot - (P_H + P_sl + dU)),
        }
        if return_details:
            u_rate = spsolve(R_UU, R_UE)
            eta_p = self.eta_bg
            sr_n = sr_stk = sr_sld = dG_ex = 0.0
            if K > 0:
                ur_pair = np.empty((K, 12))
                for c in range(6):
                    ur_pair[:, c] = u_rate[6 * ii + c]
                    ur_pair[:, 6 + c] = u_rate[6 * jj + c]
                vn_r = np.sum(cn * ur_pair, axis=1) + en
                vt_r = np.einsum('kai,ki->ka', Ct, ur_pair) + et_vec
                eta_p += float(np.sum(Rn * vn_r * en + Rt * np.sum(vt_r * et_vec, axis=1))) / self.V
                sgn_dir = 1.0 if gdot >= 0 else -1.0
                for idx in np.where(act)[0]:
                    sr_n += (-vn_r[idx] * fn[idx]) / self.V
                    ft_v = ft_vec[idx]; vtr = vt_r[idx]; vnr = vn_r[idx]
                    st_r = float(np.dot(vtr, ft_v)) / self.V
                    if sl_mask[idx]:
                        sr_sld += st_r
                    else:
                        sr_stk += st_r
                    ftn = float(np.linalg.norm(ft_v))
                    if self.mu * fn[idx] > 0 and ftn >= self.mu * fn[idx] * (1.0 - 1e-10):
                        # 3D circular Coulomb cone: exact signed sum over ALL cone contacts.
                        # Only radial component along ft_hat loses stiffness; q_c > 0 slides on +sgn_dir*dg (+1),
                        # q_c < 0 slides on -sgn_dir*dg (-1). (Hookean alpha=1 here.)
                        ft_hat = ft_v / ftn
                        v_par = float(np.dot(ft_hat, vtr))
                        q_c = sgn_dir * (self.k_t * v_par + self.mu * self.k_n * vnr)
                        sig_sl = 1.0 if q_c > 0.0 else (-1.0 if q_c < 0.0 else 0.0)
                        dG_ex += sig_sl * (self.k_t * v_par * v_par + self.mu * self.k_n * vnr * v_par) / self.V
            res.update({
                'eta_H_pure': eta_p, 'sigma_H_pure': eta_p * gdot,
                'sigma_res': sTot - eta_p * gdot, 'sigma_H_from_C': sH - eta_p * gdot,
                'sr_n': sr_n, 'sr_stk': sr_stk, 'sr_sld': sr_sld, 'dG_exact': dG_ex,
            })
        return res

    def step_fast(self, gdot, dt, max_iter=12):
        ii, jj, rv, r, delta_old, n, li, lj, en, et_vec, Rn, Rt = self._pair_geom_lub()
        K = len(ii)
        cn, Ct = self._pair_operators(n, li, lj)
        act_old = delta_old > 0.0
        xi_old = np.zeros((K, 3))
        fn_old = np.zeros(K)
        for idx in np.where(act_old)[0]:
            xi_old[idx] = self._project_xi((int(ii[idx]), int(jj[idx])), n[idx])
            fn_old[idx] = self.k_n * delta_old[idx]

        R_UE_lub = np.zeros(6 * self.N)
        if K > 0:
            rhs_loc = -(Rn * en)[:, None] * cn - np.einsum('k,ka,kai->ki', Rt, et_vec, Ct)
            for c in range(6):
                np.add.at(R_UE_lub, 6 * ii + c, rhs_loc[:, c])
                np.add.at(R_UE_lub, 6 * jj + c, rhs_loc[:, 6 + c])

        state = np.zeros(K, dtype=np.int8)
        state[act_old] = 1
        u_prev = None
        for _ in range(max_iter):
            act = state != 0
            stk = state == 1
            Rn_t = Rn + np.where(act, dt * self.k_n, 0.0)
            Rt_t = Rt + np.where(stk, dt * self.k_t, 0.0)
            F_C = np.zeros(6 * self.N)
            for idx in np.where(act)[0]:
                i, j = int(ii[idx]), int(jj[idx])
                fn_rhs = fn_old[idx] - dt * self.k_n * en[idx] * gdot
                if stk[idx]:
                    ft_rhs = self.k_t * (xi_old[idx] + dt * et_vec[idx] * gdot)
                else:
                    if u_prev is not None:
                        up = np.concatenate([u_prev[6*i:6*i+6], u_prev[6*j:6*j+6]])
                        vn_p = float(np.dot(cn[idx], up)) + en[idx] * gdot
                        vt_p = Ct[idx] @ up + et_vec[idx] * gdot
                        fn_e = max(0.0, fn_old[idx] - dt * self.k_n * vn_p)
                        xt = xi_old[idx] + dt * vt_p
                    else:
                        fn_e = max(0.0, fn_old[idx])
                        xt = xi_old[idx]
                    xtn = float(np.linalg.norm(xt))
                    ft_rhs = (self.mu * fn_e / xtn) * xt if xtn > 0 else np.zeros(3)
                fc_loc = fn_rhs * cn[idx] - Ct[idx].T @ ft_rhs
                for c in range(6):
                    F_C[6 * i + c] += fc_loc[c]
                    F_C[6 * j + c] += fc_loc[6 + c]
            R_mat = self._assemble_mat(ii, jj, cn, Ct, Rn_t, Rt_t)
            u = spsolve(R_mat, R_UE_lub * gdot + F_C)
            if K > 0:
                u_pair = np.empty((K, 12))
                for c in range(6):
                    u_pair[:, c] = u[6 * ii + c]
                    u_pair[:, 6 + c] = u[6 * jj + c]
                vn = np.sum(cn * u_pair, axis=1) + en * gdot
                vt = np.einsum('kai,ki->ka', Ct, u_pair) + et_vec * gdot
                dp = delta_old - vn * dt
                om = dp > 0.0
                xt = xi_old + vt * dt
                ftn = np.linalg.norm(self.k_t * xt, axis=1)
                cap = self.mu * np.maximum(0.0, fn_old - dt * self.k_n * vn)
                new_state = np.zeros(K, dtype=np.int8)
                new_state[om & (ftn <= cap)] = 1
                new_state[om & (ftn > cap)] = 2
            else:
                new_state = state
            chg = int(np.sum(new_state != state))
            state = new_state
            u_prev = u
            if chg == 0:
                break

        self.pos[:, 0] += (u[0::6] + gdot * self.pos[:, 1]) * dt
        self.pos[:, 1] += u[1::6] * dt
        self.pos[:, 2] += u[2::6] * dt
        self.gamma += gdot * dt
        self.pos = le_wrap_3d(self.pos, self.L, self.gamma)

        new_xi = {}
        new_sl = {}
        if K > 0:
            dn = self.pos[jj] - self.pos[ii]
            my = np.rint(dn[:, 1] / self.L)
            dn[:, 1] -= my * self.L; dn[:, 0] -= my * self.gamma * self.L
            dn[:, 0] -= np.rint(dn[:, 0] / self.L) * self.L
            dn[:, 2] -= np.rint(dn[:, 2] / self.L) * self.L
            rr = np.linalg.norm(dn, axis=1)
            dnew = (self.a[ii] + self.a[jj]) - rr
            for idx in np.where(dnew > 0.0)[0]:
                nn = dn[idx] / rr[idx]
                xt = xi_old[idx] + vt[idx] * dt
                xt = xt - float(np.dot(xt, nn)) * nn
                xtn = float(np.linalg.norm(xt))
                cap = self.mu * self.k_n * dnew[idx]
                key = (int(ii[idx]), int(jj[idx]))
                if self.k_t * xtn > cap and xtn > 0.0:
                    new_xi[key] = xt * (cap / (self.k_t * xtn))
                    new_sl[key] = True
                else:
                    new_xi[key] = xt
                    new_sl[key] = False
        self.xi = new_xi
        self.last_sliding = new_sl

    def step_fast_midpoint(self, gdot, dt):
        """2nd-order midpoint (RK2) step for time-reversible 3D fast minor loops."""
        st0 = self.copy_state()
        self.step_fast(gdot, 0.5 * dt)
        ii, jj, rv, r, delta, n, li, lj, en, et_vec, Rn, Rt = self._pair_geom_lub()
        K = len(ii)
        cn, Ct = self._pair_operators(n, li, lj)
        act = delta > 0.0
        F_C = np.zeros(6 * self.N)
        if np.any(act):
            for idx in np.where(act)[0]:
                i, j = int(ii[idx]), int(jj[idx])
                fn_v = self.k_n * delta[idx]
                xi_v = self._project_xi((i, j), n[idx])
                ft_v = self.k_t * xi_v
                ftn = float(np.linalg.norm(ft_v))
                if ftn > self.mu * fn_v and ftn > 0.0:
                    ft_v = ft_v * (self.mu * fn_v / ftn)
                fc_loc = fn_v * cn[idx] - Ct[idx].T @ ft_v
                for c in range(6):
                    F_C[6 * i + c] += fc_loc[c]
                    F_C[6 * j + c] += fc_loc[6 + c]
        R_UU = self._assemble_mat(ii, jj, cn, Ct, Rn, Rt)
        R_UE = np.zeros(6 * self.N)
        if K > 0:
            rhs_loc = -(Rn * en)[:, None] * cn - np.einsum('k,ka,kai->ki', Rt, et_vec, Ct)
            for c in range(6):
                np.add.at(R_UE, 6 * ii + c, rhs_loc[:, c])
                np.add.at(R_UE, 6 * jj + c, rhs_loc[:, 6 + c])
        u = spsolve(R_UU, R_UE * gdot + F_C)
        if K > 0:
            u_pair = np.empty((K, 12))
            for c in range(6):
                u_pair[:, c] = u[6 * ii + c]
                u_pair[:, 6 + c] = u[6 * jj + c]
            vt_mid = np.einsum('kai,ki->ka', Ct, u_pair) + et_vec * gdot
        else:
            vt_mid = np.zeros((0, 3))
        dy_h = self.pos[:, 1] - st0['pos'][:, 1]
        dy_h -= np.rint(dy_h / self.L) * self.L
        y_mid_unw = st0['pos'][:, 1] + dy_h
        pos_new = st0['pos'].copy()
        pos_new[:, 0] += (u[0::6] + gdot * y_mid_unw) * dt
        pos_new[:, 1] += u[1::6] * dt
        pos_new[:, 2] += u[2::6] * dt
        gamma_new = st0['gamma'] + gdot * dt
        self.pos = le_wrap_3d(pos_new, self.L, gamma_new)
        self.gamma = gamma_new
        new_xi = {}
        new_sl = {}
        if K > 0:
            dn = self.pos[jj] - self.pos[ii]
            my = np.rint(dn[:, 1] / self.L)
            dn[:, 1] -= my * self.L; dn[:, 0] -= my * self.gamma * self.L
            dn[:, 0] -= np.rint(dn[:, 0] / self.L) * self.L
            dn[:, 2] -= np.rint(dn[:, 2] / self.L) * self.L
            rr = np.linalg.norm(dn, axis=1)
            dnew = (self.a[ii] + self.a[jj]) - rr
            xi0 = st0['xi']
            for idx in np.where(dnew > 0.0)[0]:
                nn = dn[idx] / rr[idx]
                key = (int(ii[idx]), int(jj[idx]))
                x0 = xi0.get(key)
                x0p = np.zeros(3) if x0 is None else x0 - float(np.dot(x0, n[idx])) * n[idx]
                xt = x0p + vt_mid[idx] * dt
                xt = xt - float(np.dot(xt, nn)) * nn
                xtn = float(np.linalg.norm(xt))
                cap = self.mu * self.k_n * dnew[idx]
                if self.k_t * xtn > cap and xtn > 0.0:
                    new_xi[key] = xt * (cap / (self.k_t * xtn))
                    new_sl[key] = True
                else:
                    new_xi[key] = xt
                    new_sl[key] = False
        self.xi = new_xi
        self.last_sliding = new_sl


def _run_3d_case(phi, g0=0.05, om=0.5, n_steps=80, s_grid=None, ds_sub=2.5e-3):
    t0 = time.time()
    sim = Suspension3D(N=64, phi=phi, mu=0.5, k_n=1000.0, delta_r=1e-2, seed=42)
    dt = (2.0 * np.pi / om) / n_steps
    for k in range(n_steps + n_steps // 6):
        sim.step_fast(g0 * om * np.cos(om * (k + 0.5) * dt), dt)
    gd = g0 * om * np.cos(om * (n_steps + n_steps // 6) * dt)
    st = sim.copy_state()
    d = sim.solve_instantaneous(gd, return_details=True)
    d0 = sim.solve_instantaneous(0.0, return_details=True)
    d2 = sim.solve_instantaneous(2.0 * gd)
    eta_fd = (d2['sigma'] - d0['sigma']) / (2.0 * gd)
    vw_err = abs(d['sigma_res'] - (d['sr_n'] + d['sr_stk'] + d['sr_sld']))
    pyth_err = abs(d['P_H'] - (d['eta_H_pure'] * gd * gd + d0['P_H']))

    dg = 1e-6; gf = 1e4 * sim.k_n; dtp = dg / gf
    p = sim.clone()
    p.set_state(st); p.step_fast(+gf, dtp); sp = p.solve_instantaneous(0.0)['sigma']
    p.set_state(st); p.step_fast(-gf, dtp); sm = p.solve_instantaneous(0.0)['sigma']
    Gp = (sp - d['sigma_res']) / dg; Gm = (d['sigma_res'] - sm) / dg
    dG_obs = Gm - Gp

    if s_grid is None:
        s_grid = np.geomspace(1e-4, 0.25, 6)
    Dp, Dm = [], []
    q = sim.clone()
    max_ret_Lm = 0.0
    d_sr_n_Lm = 0.0
    for s in s_grid:
        for lbl, dsgn, arr in [('+', +1.0, Dp), ('-', -1.0, Dm)]:
            q.set_state(st)
            ns = max(2, int(np.ceil(s / ds_sub)))
            dtt = (s / ns) / gf
            for _ in range(ns): q.step_fast_midpoint(dsgn * gf, dtt)
            for _ in range(ns): q.step_fast_midpoint(-dsgn * gf, dtt)
            de = q.solve_instantaneous(0.0, return_details=True)
            arr.append(d['sigma_res'] - de['sigma'] if lbl == '+' else de['sigma'] - d['sigma_res'])
            if lbl == '-' and s == s_grid[-1]:
                dd = q.pos - st['pos']; dd -= np.rint(dd / sim.L) * sim.L
                max_ret_Lm = float(np.max(np.linalg.norm(dd, axis=1)))
                d_sr_n_Lm = float(de['sr_n'] - d0['sr_n'])
    Dp = np.array(Dp); Dm = np.array(Dm)
    M_max = float(0.5 * (Dp[-1] - Dm[-1]))
    el = time.time() - t0
    print(f"=== 3D FRICTIONAL SPHERE SUSPENSION CHECK (N=64, phi={phi:.2f}, mu=0.5) ===", flush=True)
    print(f"  time={el:.1f}s, z={2*d['n_contacts']/64:.2f}, slide={d['n_slide']}/{d['n_contacts']}")
    print(f"  power_res={d['power_res']:.3e}, |eta_fd-eta_p|={abs(eta_fd-d['eta_H_pure']):.3e}, vw_err={vw_err:.3e}, pyth_err={pyth_err:.3e}")
    print(f"  G+={Gp:.2f}, G-={Gm:.2f}, dG_obs={dG_obs:.4f}, dG_ex={d['dG_exact']:.4f}")
    print(f"  sH={d['sigma_H']:.4f}, sHpur={d['sigma_H_pure']:.4f}, sC={d['sigma_C']:.4f}, sHC/sC={d['sigma_H_from_C']/(abs(d['sigma_C'])+1e-12):+.4f}")
    print(f"  sr_n={d['sr_n']:.4f}, sr_stk={d['sr_stk']:.4f}, sr_sld={d['sr_sld']:.4f} | sr_t={d['sr_stk']+d['sr_sld']:.4f} | sr_sld/sC_sld={d['sr_sld']/(d['sigma_C_t_slide']+1e-12):.2f}x")
    print(f"  3D midpoint twin-loop (ds={ds_sub:.1e}): M_max({s_grid[-1]:.2f})={M_max:.4f} (M/sr_t={M_max/(d['sr_stk']+d['sr_sld']):.3f}), |dx|={max_ret_Lm:.2e}, d_sr_n={d_sr_n_Lm:+.2e}", flush=True)
    return {k: float(v) for k, v in d.items() if np.isscalar(v)} | {
        'Gp': float(Gp), 'Gm': float(Gm), 'dG_obs': float(dG_obs),
        'pyth_err': float(pyth_err), 'M_max': M_max,
        'ds_sub_midpoint': float(ds_sub), 'max_ret_disp_Lm': max_ret_Lm, 'spurious_d_sr_n_Lm': d_sr_n_Lm,
        'Dp': Dp.tolist(), 'Dm': Dm.tolist(), 's_grid': s_grid.tolist(),
    }


def main():
    res = {
        'phi_058': _run_3d_case(0.58),
        'phi_064': _run_3d_case(0.64),
    }
    import os
    out_p = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'check_3d.json')
    with open(out_p, 'w') as f:
        json.dump(res, f, indent=2)
    print(f"Saved {out_p}", flush=True)


if __name__ == "__main__":
    main()
