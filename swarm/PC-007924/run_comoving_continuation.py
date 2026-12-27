"""
Co-moving-frame fully coupled traveling-wave Newton continuation solver for PC-007924.
Eliminates time-splitting stiffness and initial-seed barriers by solving simultaneously for
(phi_p, phi, f, s_w, P_tot, dP_w, u, c) in the co-moving frame xi = x + c*t with smooth
phase-pinning sum_i (x_i - x_pin) * tw_i^2 = 0 and C^infinity smooth upwinding.

Extends PERC solutions an order of magnitude below the time-marching convergence limit:
  1. Permeability continuation km = 100 -> 70 -> 50 -> 30 -> 20 -> 10 (L=0.2 m, R=5.15 mm)
  2. Length sweep at lowered permeability km = 20 (L = 0.1, 0.2, 0.4 m)
  3. Pipe radius continuation R = 5.15 -> 7 -> 10 -> 14 mm at fixed L = 0.2 m and
     R = 5.15 -> 7 -> 10 -> 15 mm at fixed L/R = 38.835 (km = 100)
  4. Grid-refinement check (Nx=48, Nr=10 vs Nx=72, Nr=14) quantifying co-moving upwind offset.
Writes comoving_continuation.csv next to this script.
"""
import csv
import os
import sys
import time
import numpy as np
from scipy.sparse import csc_matrix, diags
from scipy.sparse.linalg import spsolve

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import sim_soliton as m


class ComovingSolver:
    def __init__(self, Nx=48, Nr=10, Lw_R=16.0, phi_b=0.405, g0=0.5, gf=0.5,
                 eps_mu=1e-2, use_perc=True, ms1=m.mu_s1, m2=m.mu_2, cv=m.c_v,
                 i0=m.I_0, Kb=m.K_bgp, Ps=m.P_star):
        self.Nx, self.Nr, self.Lw_R = Nx, Nr, Lw_R
        self.phi_b, self.g0, self.gf, self.eps_mu = phi_b, g0, gf, eps_mu
        self.use_perc = use_perc
        self.ms1, self.m2, self.cv, self.i0, self.Kb, self.Ps = ms1, m2, cv, i0, Kb, Ps

        self.tc, _, ts_wc, gs_wc = m.compute_wc_curve(phi_b, ms1, m2, cv, i0, Kb, Ps)
        self.eta0 = m.eta_S * (m.phi0 - phi_b) ** (-2)
        self.J_sc = m.eta_l / (4.0 * self.eta0)
        self.Ps_nd = Ps / self.tc
        R_ref = 5.15e-3
        Qc_ref = np.pi * R_ref ** 3 * self.tc / (4 * self.eta0)
        vv = np.isfinite(gs_wc) & (ts_wc <= 0.85 * self.tc)
        t_ref = ts_wc[vv][-1]
        q_ref = np.pi * R_ref ** 3 / t_ref ** 3 * np.trapezoid(ts_wc[vv] ** 2 * gs_wc[vv], ts_wc[vv]) / Qc_ref
        self.c_lam = (t_ref / self.tc) / q_ref

        self.dx = Lw_R / Nx
        self.dr = 1.0 / Nr
        self.x = np.linspace(-Lw_R + 0.5 * self.dx, -0.5 * self.dx, Nx)
        self.r = np.linspace(0.5 * self.dr, 1.0 - 0.5 * self.dr, Nr)
        self.rf = np.linspace(0.0, 1.0, Nr + 1)
        self.W_r = (self.rf[1:] ** 3 - self.rf[:-1] ** 3) / 3.0
        self.w_r = self.rf[1:] ** 2 - self.rf[:-1] ** 2
        self.x_frac = -self.x / Lw_R
        self.x_pin = -0.5 * Lw_R
        self.Npsi = Nx * Nr

        rows, cols, vals = [], [], []
        vol = np.zeros(self.Npsi)
        for i in range(Nx):
            for j in range(Nr):
                idx = i * Nr + j
                vol[idx] = (self.rf[j + 1] ** 2 - self.rf[j] ** 2) * self.dx
                diag = 0.0
                for ii in (i - 1, i + 1):
                    c = (self.rf[j + 1] ** 2 - self.rf[j] ** 2) / self.dx
                    if 0 <= ii < Nx:
                        rows.append(idx); cols.append(ii * Nr + j); vals.append(-c); diag += c
                    else:
                        diag += 2.0 * c
                for jj, rff in ((j - 1, self.rf[j]), (j + 1, self.rf[j + 1])):
                    if 0 <= jj < Nr:
                        c = 2.0 * rff * self.dx / self.dr
                        rows.append(idx); cols.append(i * Nr + jj); vals.append(-c); diag += c
                rows.append(idx); cols.append(idx); vals.append(diag)
        self.M_lap = csc_matrix((vals, (rows, cols)), shape=(self.Npsi, self.Npsi))
        self.vol = vol

        pt_r, pt_c, pt_v, tw_r, tw_c, tw_v = [], [], [], [], [], []
        for i in range(Nx - 1):
            pt_r += [i, i]; pt_c += [i, i + 1]; pt_v += [1.0, -1.0]
            tw_r += [i, i]; tw_c += [i, i + 1]; tw_v += [-self.dx, -self.dx]
        pt_r.append(Nx - 1); pt_c.append(Nx - 1); pt_v.append(1.0)
        tw_r.append(Nx - 1); tw_c.append(Nx - 1); tw_v.append(-self.dx)
        self.M_pt = csc_matrix((pt_v, (pt_r, pt_c)), shape=(Nx, Nx))
        self.M_pt_tw = csc_matrix((tw_v, (tw_r, tw_c)), shape=(Nx, Nx))

        self.Ntot = 3 * self.Npsi + 2 * Nx + 3
        self.i_pps = 0
        self.i_phi = self.Npsi
        self.i_f   = 2 * self.Npsi
        self.i_sw  = 3 * self.Npsi
        self.i_pt  = 3 * self.Npsi + Nx
        self.i_dpw = 3 * self.Npsi + 2 * Nx
        self.i_u   = self.i_dpw + 1
        self.i_c   = self.i_dpw + 2

        self.stride = 5
        self.color_groups = []
        for base in (self.i_pps, self.i_phi, self.i_f):
            for j in range(Nr):
                for mod in range(self.stride):
                    cols_g = [base + i * Nr + j for i in range(mod, Nx, self.stride)]
                    if cols_g:
                        self.color_groups.append((cols_g, "2d", mod))
        for base in (self.i_sw, self.i_pt):
            for mod in range(self.stride):
                cols_g = [base + i for i in range(mod, Nx, self.stride)]
                if cols_g:
                    self.color_groups.append((cols_g, "1d", mod))
        for idx in (self.i_dpw, self.i_u, self.i_c):
            self.color_groups.append(([idx], "scalar", -1))

        self.row_x = np.empty(self.Ntot, dtype=int)
        x_2d = np.repeat(np.arange(Nx), Nr)
        self.row_x[self.i_pps:self.i_phi] = x_2d
        self.row_x[self.i_phi:self.i_f]   = x_2d
        self.row_x[self.i_f:self.i_sw]    = x_2d
        self.row_x[self.i_sw:self.i_pt]   = np.arange(Nx)
        self.row_x[self.i_pt:self.i_dpw]  = np.arange(Nx)
        self.row_x[self.i_dpw:]           = -1

    def pack(self, pps, phi, f, sw, pt, dpw, u, c):
        return np.concatenate([pps.ravel(), phi.ravel(), f.ravel(), sw, pt, [dpw, u, c]])

    def unpack(self, z):
        Nx, Nr = self.Nx, self.Nr
        return (
            z[self.i_pps:self.i_phi].reshape(Nx, Nr),
            z[self.i_phi:self.i_f].reshape(Nx, Nr),
            z[self.i_f:self.i_sw].reshape(Nx, Nr),
            z[self.i_sw:self.i_pt],
            z[self.i_pt:self.i_dpw],
            float(z[self.i_dpw]),
            float(z[self.i_u]),
            float(z[self.i_c]),
        )

    def residual(self, z, tw_bar, L_nd, C_D):
        Nx, Nr, dx, dr = self.Nx, self.Nr, self.dx, self.dr
        pps, phi_v, f_v, sw, pt, dpw, u_v, c_v = self.unpack(z)
        tv = np.exp(np.clip(sw, -6.0, 12.0))
        psi_v = pps / C_D
        P_lam = self.c_lam * u_v / m.mu_ref
        P_perc = (pt - dpw * self.x_frac) if self.use_perc else np.zeros(Nx)
        Pp_raw = P_lam + P_perc[:, None] + psi_v
        Pp = m.softplus(Pp_raw - 0.05, 0.05) + 0.05
        tau_2d = tv[:, None] * self.r[None, :]
        mu_t = tau_2d / Pp
        f_cl = np.clip(f_v, 0.0, 1.0)
        phi_cl = np.clip(phi_v, 0.20, m.phi0 - 1e-5)
        J_2d = m.invert_J_quad(mu_t, f_cl, self.eps_mu, self.ms1, self.m2, self.cv, self.i0)
        gdot = J_2d * Pp / self.J_sc
        phiJ = m.phi0 - (m.phi0 - m.phi1) * f_cl
        phi_st = m.phi_st_bgp(phiJ, J_2d, self.Kb)
        S_sc = (1.0 / (phi_cl * self.g0)) * gdot * (phi_v - phi_st)

        ux = np.cumsum((gdot[:, ::-1] * dr), axis=1)[:, ::-1] - 0.5 * gdot * dr
        ux_ext = np.vstack([ux[0:1, :], ux, ux[-1:, :]])
        dux_dx = (ux_ext[2:, :] - ux_ext[:-2, :]) / (2.0 * dx)
        rur_f = np.zeros((Nx, Nr + 1))
        for j in range(Nr):
            rur_f[:, j + 1] = rur_f[:, j] - dux_dx[:, j] * self.r[j] * dr
        ur_c = 0.5 * (rur_f[:, :-1] / np.maximum(self.rf[:-1][None, :], 0.5 * dr) + rur_f[:, 1:] / self.rf[1:][None, :])
        ur_c[:, 0] = 0.5 * rur_f[:, 1] / self.rf[1]

        pf = dpw * self.x_frac[:, None] - psi_v
        pf_x = np.zeros_like(pf)
        pf_x[1:-1, :] = (pf[2:, :] - pf[:-2, :]) / (2.0 * dx)
        pf_x[0, :] = (pf[1, :] - dpw) / (1.5 * dx)
        pf_x[-1, :] = (0.0 - pf[-2, :]) / (1.5 * dx)
        pf_r = np.zeros_like(pf)
        pf_r[:, 1:-1] = (pf[:, 2:] - pf[:, :-2]) / (2.0 * dr)
        pf_r[:, 0] = (pf[:, 1] - pf[:, 0]) / dr
        pf_r[:, -1] = (pf[:, -1] - pf[:, -2]) / dr

        vx = ux + C_D * pf_x + c_v
        vr = ur_c + C_D * pf_r

        eps_v = 1e-4
        vxp = 0.5 * (vx + np.sqrt(vx * vx + eps_v * eps_v))
        vxn = 0.5 * (vx - np.sqrt(vx * vx + eps_v * eps_v))
        vrp = 0.5 * (vr + np.sqrt(vr * vr + eps_v * eps_v))
        vrn = 0.5 * (vr - np.sqrt(vr * vr + eps_v * eps_v))

        phi_xL = np.vstack([np.full((1, Nr), self.phi_b), phi_v[:-1, :]])
        phi_xR = np.vstack([phi_v[1:, :], phi_v[-1:, :]])
        adv_phi_x = vxp * (phi_v - phi_xL) / dx + vxn * (phi_xR - phi_v) / dx
        phi_rL = np.hstack([phi_v[:, 0:1], phi_v[:, :-1]])
        phi_rR = np.hstack([phi_v[:, 1:], phi_v[:, -1:]])
        adv_phi_r = vrp * (phi_v - phi_rL) / dr + vrn * (phi_rR - phi_v) / dr

        f_eq = np.exp(-self.Ps_nd / np.maximum(Pp, 1e-4))
        f_xL = np.vstack([np.zeros((1, Nr)), f_v[:-1, :]])
        f_xR = np.vstack([f_v[1:, :], f_v[-1:, :]])
        adv_f_x = vxp * (f_v - f_xL) / dx + vxn * (f_xR - f_v) / dx
        f_rL = np.hstack([f_v[:, 0:1], f_v[:, :-1]])
        f_rR = np.hstack([f_v[:, 1:], f_v[:, -1:]])
        adv_f_r = vrp * (f_v - f_rL) / dr + vrn * (f_rR - f_v) / dr

        R_p   = self.M_lap @ pps.ravel() - self.vol * S_sc.ravel()
        R_phi = (adv_phi_x + adv_phi_r + (gdot / self.g0) * (phi_v - phi_st)).ravel()
        R_f   = (adv_f_x + adv_f_r - (gdot / self.gf) * (f_eq - f_v)).ravel()
        R_tw  = (gdot @ self.W_r) - u_v
        R_pt  = self.M_pt @ pt + self.M_pt_tw @ tv
        R_dpw = np.array([dpw - 2.0 * dx * np.sum(tv)])
        R_u   = np.array([0.5 * dpw + (L_nd - self.Lw_R) * self.c_lam * u_v - L_nd * tw_bar])
        tw2 = tv * tv
        R_pin = np.array([np.sum((self.x - self.x_pin) * tw2) / max(np.sum(tw2), 1.0)])
        return np.concatenate([R_p, R_phi, R_f, R_tw, R_pt, R_dpw, R_u, R_pin])

    def jacobian_colored(self, z, r0, tw_bar, L_nd, C_D):
        Nx = self.Nx
        row_x = self.row_x
        rows, cols, vals = [], [], []
        for cols_g, kind, mod in self.color_groups:
            if kind == "scalar":
                c_idx = cols_g[0]
                h = 1e-7 * max(abs(z[c_idx]), 1.0)
                zp = z.copy(); zp[c_idx] += h
                dr = (self.residual(zp, tw_bar, L_nd, C_D) - r0) / h
                nz = np.where(np.abs(dr) > 1e-14)[0]
                rows.extend(nz.tolist()); cols.extend([c_idx] * len(nz)); vals.extend(dr[nz].tolist())
            else:
                zp = z.copy()
                hs = np.array([1e-7 * max(abs(z[c]), 1e-2) for c in cols_g])
                for c, h in zip(cols_g, hs):
                    zp[c] += h
                dr = self.residual(zp, tw_bar, L_nd, C_D) - r0
                for idx_in_g, (c, h) in enumerate(zip(cols_g, hs)):
                    i_col = mod + idx_in_g * self.stride
                    mask = (row_x >= 0) & (row_x >= i_col - 2) & (row_x <= i_col + 2)
                    nz = np.where(mask & (np.abs(dr) > 1e-14 * h))[0]
                    if len(nz):
                        rows.extend(nz.tolist())
                        cols.extend([c] * len(nz))
                        vals.extend((dr[nz] / h).tolist())
        _, _, _, sw, _, _, _, _ = self.unpack(z)
        tv = np.exp(np.clip(sw, -6.0, 12.0))
        tw2 = tv * tv
        S2 = max(np.sum(tw2), 1.0)
        R_pin_val = np.sum((self.x - self.x_pin) * tw2) / S2
        for i in range(Nx):
            rows.append(self.i_dpw); cols.append(self.i_sw + i); vals.append(-2.0 * self.dx * tv[i])
            dpin = 2.0 * tw2[i] * ((self.x[i] - self.x_pin) - R_pin_val) / S2
            rows.append(self.i_c); cols.append(self.i_sw + i); vals.append(dpin)
        return csc_matrix((vals, (rows, cols)), shape=(self.Ntot, self.Ntot))

    def solve(self, z0, tw_bar, L_nd, C_D, max_it=30, tol=1e-7):
        z = z0.copy()
        lam = 0.0
        err = np.inf
        for it in range(max_it):
            r = self.residual(z, tw_bar, L_nd, C_D)
            sc = np.ones(self.Ntot)
            sc[self.i_pps:self.i_phi] = max(np.max(np.abs(self.M_lap @ z[self.i_pps:self.i_phi])), 1e-4)
            sc[self.i_phi:self.i_f] = 0.05
            sc[self.i_f:self.i_sw] = 1.0
            sc[self.i_sw:self.i_pt] = max(abs(z[self.i_u]), 0.1)
            sc[self.i_pt:self.i_dpw] = max(abs(z[self.i_dpw]), 1.0)
            sc[self.i_dpw] = max(abs(z[self.i_dpw]), 1.0)
            sc[self.i_u] = L_nd * tw_bar
            sc[self.i_c] = 1.0
            err = float(np.max(np.abs(r / sc)))
            if err < tol:
                return z, True, err, it
            J = self.jacobian_colored(z, r, tw_bar, L_nd, C_D)
            if lam > 0.0:
                diag_sc = np.maximum(np.abs(J.diagonal()), 1e-2)
                J = J + diags(lam * diag_sc, format="csc")
            step = spsolve(J, -r)
            if not np.all(np.isfinite(step)):
                lam = 1e-4 if lam == 0.0 else min(lam * 10.0, 1e6)
                continue
            alpha = 1.0
            dsw = np.max(np.abs(step[self.i_sw:self.i_pt]))
            if dsw > 1.5: alpha = min(alpha, 1.5 / dsw)
            dphi = np.max(np.abs(step[self.i_phi:self.i_f]))
            if dphi > 0.03: alpha = min(alpha, 0.03 / dphi)
            df = np.max(np.abs(step[self.i_f:self.i_sw]))
            if df > 0.3: alpha = min(alpha, 0.3 / df)
            if step[self.i_u] < 0 and z[self.i_u] + alpha * step[self.i_u] < 1e-4:
                alpha = min(alpha, max(0.5 * (z[self.i_u] - 1e-4) / (-step[self.i_u]), 1e-3))
            m0 = float(np.sum((r / sc) ** 2))
            ok = False
            for _ in range(12):
                zt = z + alpha * step
                zt[self.i_phi:self.i_f] = np.clip(zt[self.i_phi:self.i_f], 0.25, m.phi0 - 1e-4)
                zt[self.i_f:self.i_sw] = np.clip(zt[self.i_f:self.i_sw], 0.0, 1.0)
                zt[self.i_sw:self.i_pt] = np.clip(zt[self.i_sw:self.i_pt], -5.0, 11.5)
                zt[self.i_dpw] = max(zt[self.i_dpw], 0.05)
                zt[self.i_u] = max(zt[self.i_u], 1e-4)
                rt = self.residual(zt, tw_bar, L_nd, C_D)
                mt = float(np.sum((rt / sc) ** 2))
                if np.isfinite(mt) and mt < m0:
                    z = zt
                    lam = max(lam * 0.2, 0.0) if lam > 1e-6 else 0.0
                    ok = True
                    break
                alpha *= 0.5
            if not ok:
                lam = 1e-4 if lam == 0.0 else min(lam * 10.0, 1e6)
        return z, False, err, max_it


def record_row(sol, z, branch, R_mm, L_m, km, C_D, err, it):
    pps, phi, f, sw, pt, dpw, u, c = sol.unpack(z)
    tw = np.exp(sw)
    ix = int(np.argmax(tw))
    half = 0.5 * tw[ix]
    xL, xR = sol.x[0], sol.x[-1]
    for i in range(ix, 0, -1):
        if tw[i - 1] <= half <= tw[i]:
            xL = sol.x[i - 1] + (half - tw[i - 1]) / (tw[i] - tw[i - 1]) * sol.dx
            break
    for i in range(ix, sol.Nx - 1):
        if tw[i] >= half >= tw[i + 1]:
            xR = sol.x[i] + (tw[i] - half) / (tw[i] - tw[i + 1]) * sol.dx
            break
    w50_c = float(xR - xL)
    w10 = float(np.sum(tw > max(2.0, 0.1 * tw[ix])) * sol.dx)
    psi = pps / C_D
    P_perc = (pt - dpw * sol.x_frac) if sol.use_perc else np.zeros(sol.Nx)
    Pp_ex = P_perc[:, None] + psi
    Pp_ex_bar = Pp_ex @ sol.w_r
    rad_frac = float(np.sqrt(((Pp_ex[ix] - Pp_ex_bar[ix]) ** 2) @ sol.w_r) / max(Pp_ex_bar[ix], 1e-6))
    dphi_bar = float((phi @ sol.w_r).max() - (phi @ sol.w_r).min())
    d_phi = float(np.max(np.sum(phi < sol.phi_b - 0.005, axis=1) * sol.dr))
    tw_lam = sol.c_lam * u
    I_sol = float(np.sum(np.maximum(tw - tw_lam, 0.0)) * sol.dx)
    I_Pp = float(np.sum(np.maximum(Pp_ex_bar, 0.0)) * sol.dx)
    mu_eff = I_sol / max(I_Pp, 1e-9)
    L_cap = (L_m / (R_mm * 1e-3)) * max(2.0 - tw_lam, 0.0) * C_D
    ell_1d = float(np.sqrt(sol.phi_b * L_cap / max(mu_eff * (c + u) * dphi_bar, 1e-9)))
    row = dict(
        branch=branch, Nx=sol.Nx, Nr=sol.Nr, R_mm=round(R_mm, 2), L_m=round(L_m, 4),
        km=round(km, 2), C_D=float(f"{C_D:.4e}"), u=round(u, 4), c=round(c, 4),
        c_over_u=round(c / max(u, 1e-6), 3), tw_max=round(float(tw[ix]), 2),
        w50=round(w50_c, 3), w50_mm=round(w50_c * R_mm, 2), w10=round(w10, 3),
        rad_rms_over_bar=round(rad_frac, 3), d_phi=round(d_phi, 3), dphi_bar=round(dphi_bar, 4),
        ell_1d_pred=round(ell_1d, 3), w50_over_1d_pred=round(w50_c / ell_1d, 3),
        newton_err=float(f"{err:.2e}"), newton_it=it,
    )
    print(
        f"  [{branch:15s}] R={R_mm:5.2f}mm L={L_m:.3f}m km={km:5.1f} CD={C_D:.2e} | "
        f"u={u:.4f} c={c:.4f} tw={tw[ix]:5.1f} | w50={w50_c:.2f}R ({w50_c*R_mm:5.2f}mm) "
        f"rad/bar={rad_frac:.3f} w50/1d={w50_c/ell_1d:.2f} (err={err:.1e})"
    )
    return row


def main():
    t0 = time.time()
    rows = []
    # Seed baseline (Nx=48, Nr=10, Lw_R=16, PERC, km=100, L=0.2m, R=5.15mm)
    res = m.run_1p5d(tw_bar_ratio=2.0, L_pipe=0.2, kap_mult=100.0, gf=0.5, g0=0.5,
                     Nx=48, Nr=10, Lw_R=16.0, t_end=4.5, dt_max=0.04, use_perc=True, eps_mu=1e-2, verbose=False)
    sol = ComovingSolver(Nx=48, Nr=10, Lw_R=16.0, use_perc=True)
    p = res["params"]; tw0 = res["tw"]
    dpw0 = 2.0 * np.sum(tw0) * sol.dx
    pt0 = (np.cumsum((tw0 * sol.dx)[::-1])[::-1] - 0.5 * tw0 * sol.dx) * 2.0
    z0 = sol.pack(p["C_D"] * res["psi"], res["phi"], res["f_st"], np.log(np.maximum(tw0, 1e-3)), pt0, dpw0, float(res["hist"][-1, 3]), 1.75)
    z_base, ok, err, it = sol.solve(z0, 2.0, 0.2 / 5.15e-3, p["C_D"], tol=1e-8)
    assert ok, f"Baseline failed: err={err}"
    CD0 = p["C_D"] / 100.0
    rows.append(record_row(sol, z_base, "km_cont", 5.15, 0.2, 100.0, p["C_D"], err, it))

    # 1. Permeability continuation km = 100 -> 70 -> 50 -> 30 -> 20 -> 10
    z_cur = z_base.copy(); km_cur = 100.0; z_km20 = None
    for km_tgt in [70.0, 50.0, 30.0, 20.0, 14.0, 10.0]:
        sub = 1
        while km_cur > km_tgt * (1.0 + 1e-6):
            km_try = max(km_tgt, km_cur * (km_tgt / km_cur) ** (1.0 / sub))
            zi = z_cur.copy(); zi[sol.i_pps:sol.i_phi] *= km_try / km_cur
            zt, ok_t, err_t, it_t = sol.solve(zi, 2.0, 0.2 / 5.15e-3, CD0 * km_try)
            if ok_t:
                z_cur = zt; km_cur = km_try; sub = 1
                if abs(km_cur - km_tgt) < 1e-3:
                    rows.append(record_row(sol, z_cur, "km_cont", 5.15, 0.2, km_tgt, CD0 * km_tgt, err_t, it_t))
                    if abs(km_tgt - 20.0) < 1e-3:
                        z_km20 = z_cur.copy()
            else:
                sub *= 2
                if sub > 4:
                    print(f"  [km_cont] Stopped near km={km_cur:.2f} (fold/jamming limit)")
                    break
        if sub > 4:
            break

    # 2. L sweep at lowered permeability km=20 (L = 0.1, 0.2, 0.4 m)
    if z_km20 is not None:
        for tgts, keepL in (([0.18, 0.16, 0.14, 0.12, 0.10], {0.10}), ([0.22, 0.25, 0.30, 0.35, 0.40], {0.40})):
            zL = z_km20.copy(); L_cur = 0.2
            for L_tgt in tgts:
                sub = 1
                while abs(L_cur - L_tgt) > 1e-4:
                    L_try = L_tgt if sub == 1 else L_cur * (L_tgt / L_cur) ** (1.0 / sub)
                    zt, ok_t, err_t, it_t = sol.solve(zL, 2.0, L_try / 5.15e-3, CD0 * 20.0)
                    if ok_t:
                        zL = zt; L_cur = L_try; sub = 1
                        if abs(L_cur - L_tgt) < 1e-3 and L_tgt in keepL:
                            rows.append(record_row(sol, zL, "L_at_km20", 5.15, L_tgt, 20.0, CD0 * 20.0, err_t, it_t))
                    else:
                        sub *= 2
                        if sub > 4:
                            print(f"  [L_at_km20] Stopped at L={L_cur:.3f}m")
                            break
                if sub > 4:
                    break

    # 3. Radius continuation: fixed L=0.2m (5.15 -> 7 -> 10 -> 14 mm) and fixed L/R=38.835 (5.15 -> 7 -> 10 -> 15 mm)
    for branch, mode_R, tgts, keep in [
        ("R_cont_fixedL", "fixedL", [6.0, 7.0, 8.0, 9.0, 10.0, 12.0, 14.0], {7.0, 10.0, 12.0, 14.0}),
        ("R_cont_fixedLR", "fixedLR", [7.0, 10.0, 13.0, 15.0], {7.0, 10.0, 13.0, 15.0}),
    ]:
        z_cur = z_base.copy(); R_cur = 5.15
        for R_tgt in tgts:
            sub = 1
            while R_cur < R_tgt * (1.0 - 1e-6):
                R_try = min(R_tgt, R_cur * (R_tgt / R_cur) ** (1.0 / sub))
                CD_cur = p["C_D"] * (5.15 / R_cur) ** 2
                CD_try = p["C_D"] * (5.15 / R_try) ** 2
                L_try = 0.2 if mode_R == "fixedL" else (0.2 / 5.15) * R_try
                zi = z_cur.copy()
                zi[sol.i_pps:sol.i_phi] *= CD_try / CD_cur
                zt, ok_t, err_t, it_t = sol.solve(zi, 2.0, L_try / (R_try * 1e-3), CD_try)
                if ok_t:
                    z_cur = zt; R_cur = R_try; sub = 1
                    if abs(R_cur - R_tgt) < 1e-3 and R_tgt in keep:
                        rows.append(record_row(sol, z_cur, branch, R_tgt, L_try, 100.0, CD_try, err_t, it_t))
                else:
                    sub *= 2
                    if sub > 4:
                        print(f"  [{branch}] Stopped near R={R_cur:.2f}mm")
                        break
            if sub > 4:
                break

    # 4. Mesh refinement check at baseline km=100 (Nx=72, Nr=14)
    res_f = m.run_1p5d(tw_bar_ratio=2.0, L_pipe=0.2, kap_mult=100.0, gf=0.5, g0=0.5,
                       Nx=72, Nr=14, Lw_R=16.0, t_end=4.5, dt_max=0.04, use_perc=True, eps_mu=1e-2, verbose=False)
    sol_f = ComovingSolver(Nx=72, Nr=14, Lw_R=16.0, use_perc=True)
    twf = res_f["tw"]; dpwf = 2.0 * np.sum(twf) * sol_f.dx
    ptf = (np.cumsum((twf * sol_f.dx)[::-1])[::-1] - 0.5 * twf * sol_f.dx) * 2.0
    z0f = sol_f.pack(p["C_D"] * res_f["psi"], res_f["phi"], res_f["f_st"], np.log(np.maximum(twf, 1e-3)), ptf, dpwf, float(res_f["hist"][-1, 3]), 1.85)
    zf, ok_f, err_f, it_f = sol_f.solve(z0f, 2.0, 0.2 / 5.15e-3, p["C_D"], tol=1e-7)
    if ok_f:
        rows.append(record_row(sol_f, zf, "mesh_check", 5.15, 0.2, 100.0, p["C_D"], err_f, it_f))

    out_path = os.path.join(HERE, "comoving_continuation.csv")
    with open(out_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)
    print(f"\nWrote {out_path} ({len(rows)} rows) in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
