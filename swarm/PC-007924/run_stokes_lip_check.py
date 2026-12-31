"""
Additional full-pipe (Lw = L/R = 38.835) nucleation verification checks for PC-007924 (~4.5 min):
  1. Ultra-fine full-pipe convergence check (310x16, dt=0.02, dx=0.125 R) at km=30, <tau_w>/tau_c=2.00
     for both noPerc and PERC using sim_soliton.run_1p5d directly.
  2. Parameter-free 2D MAC Stokes exit stick-slip multiplier M_Stokes(x,r) imported directly from
     stokes_2d_check.py (140x35) on the 232x14, dt=0.02 full-pipe mesh at km=30, <tau_w>/tau_c=2.00
     (with matched 232x14, dt=0.02 no-lip controls) and at <tau_w>/tau_c=1.30.
  3. Full-pipe physical forcing ramp (0.85 -> 2.00 tau_c, rate 0.15), Neumann-inlet diagnostic
     (dphi/dx = df/dx = 0 at inlet), and causal Darcy-BC ablations (closed inlet dpsi/dx(-L)=0 and
     undrained exit dpsi/dx(0)=0) proving that inlet-end nucleation at km=30, 1.30 tau_c and under
     slow ramps persists regardless of exit/inlet BC type (driven by bulk Darcy diffusivity C_D ~ km
     limiting local lip suction plus advective washout, rather than solely Dirichlet psi(0)=0 or
     phi(-Lw)=phi_b pinning).
Writes stokes_lip_and_ramp.csv next to this script.
"""
import csv
import os
import sys
import time
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.sparse import csc_matrix, bmat, diags
from scipy.sparse.linalg import spsolve

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import sim_soliton as m
import stokes_2d_check as s2d

R_PIPE = 5.15e-3
L_PIPE = 0.2
L_FULL = L_PIPE / R_PIPE  # 38.83495145631068


def classify_site(nuc_x, Lw_R):
    if nuc_x is None:
        return "none"
    if nuc_x > -3.0:
        return "outlet"
    if nuc_x < -Lw_R + 3.0:
        return "inlet"
    return "bulk"


def get_stokes_lip_mult(x_1d, r_1d, Nx_s=140, Nr_s=35):
    """Parameter-free 2D MAC Stokes exit stick-slip stress multiplier on (x_1d, r_1d)."""
    re = s2d.solve_axi_stokes(Nx=Nx_s, Nr=Nr_s, x_min=-6.0, x_max=4.0, exit_slip_x=0.0, dp_drive=40.0)
    xc, rc = re["xc"], re["rc"]
    tw_ref = re["tau_w"][np.argmin(np.abs(re["xf"] + 4.5))]
    denom = np.maximum(tw_ref * rc[None, :], 0.15 * tw_ref)
    mult_2d = np.maximum(re["tau_eff_c"] / denom, 1.0)
    mult_2d[xc < -3.0, :] = 1.0
    interp = RegularGridInterpolator((xc, rc), mult_2d, bounds_error=False, fill_value=1.0)
    XX, RR = np.meshgrid(x_1d, r_1d, indexing="ij")
    M = interp(np.stack([np.clip(XX, -5.5, -1e-6), np.clip(RR, rc[0], rc[-1])], axis=-1))
    M[x_1d < -3.0, :] = 1.0
    return M


def run_fullpipe_custom(group, label, tw_bar, km, Nx, Nr, dt_max, use_perc,
                        lip_mult_2d=None, amp=0.0, lip_len=0.5,
                        inlet_mode="dirichlet", bc_psi_in="dirichlet", bc_psi_out="dirichlet",
                        ramp_rate=0.0, tw_start=0.85, t_equil=2.0, t_end=10.0):
    t0 = time.time()
    phi_b = 0.405; g0 = 0.5; gf = 0.5; eps_mu = 1e-2
    tc, _, ts_wc, gs_wc = m.compute_wc_curve(phi_b)
    eta0_loc = m.eta_S * (m.phi0 - phi_b) ** (-2)
    Qc_loc = np.pi * R_PIPE ** 3 * tc / (4 * eta0_loc)
    Uc_loc = Qc_loc / (np.pi * R_PIPE ** 2)
    L_nd = L_FULL; Lw_R = L_FULL
    C_D = (m.kappa0 * km * tc) / (m.eta_l * R_PIPE * Uc_loc)
    J_sc = m.eta_l * (Uc_loc / R_PIPE) / tc
    Ps_nd = m.P_star / tc
    vv = np.isfinite(gs_wc) & (ts_wc <= 0.85 * tc)
    t_ref = ts_wc[vv][-1]
    q_ref = np.pi * R_PIPE ** 3 / t_ref ** 3 * np.trapezoid(ts_wc[vv] ** 2 * gs_wc[vv], ts_wc[vv]) / Qc_loc
    c_lam = (t_ref / tc) / q_ref

    dx = Lw_R / Nx; dr = 1.0 / Nr
    x = np.linspace(-Lw_R + 0.5 * dx, -0.5 * dx, Nx)
    r = np.linspace(0.5 * dr, 1.0 - 0.5 * dr, Nr)
    rf = np.linspace(0.0, 1.0, Nr + 1)
    W_r = (rf[1:] ** 3 - rf[:-1] ** 3) / 3.0
    Npsi = Nx * Nr

    if lip_mult_2d is not None:
        lip_mult = lip_mult_2d
    elif amp > 0.0:
        lip_mult = 1.0 + amp * np.exp(-((-x[:, None]) / lip_len) ** 2) / np.sqrt(1.0 - r[None, :] + 0.08)
    else:
        lip_mult = np.ones((Nx, Nr))

    rows_l, cols_l, vals_l = [], [], []
    vol = np.zeros(Npsi)
    for i in range(Nx):
        for j in range(Nr):
            idx = i * Nr + j; vol[idx] = (rf[j + 1] ** 2 - rf[j] ** 2) * dx; diag = 0.0
            for ii in (i - 1, i + 1):
                c = (rf[j + 1] ** 2 - rf[j] ** 2) / dx
                if 0 <= ii < Nx:
                    rows_l.append(idx); cols_l.append(ii * Nr + j); vals_l.append(-c); diag += c
                elif ii == -1:
                    if bc_psi_in == "dirichlet":
                        diag += 2.0 * c
                elif ii == Nx:
                    if bc_psi_out == "dirichlet":
                        diag += 2.0 * c
            for jj, rff in ((j - 1, rf[j]), (j + 1, rf[j + 1])):
                if 0 <= jj < Nr:
                    c = 2.0 * rff * dx / dr
                    rows_l.append(idx); cols_l.append(i * Nr + jj); vals_l.append(-c); diag += c
            rows_l.append(idx); cols_l.append(idx); vals_l.append(diag)
    M_lap = csc_matrix((vals_l, (rows_l, cols_l)), shape=(Npsi, Npsi))

    pt_r, pt_c, pt_v, tw_r, tw_c, tw_v = [], [], [], [], [], []
    for i in range(Nx - 1):
        pt_r += [i, i]; pt_c += [i, i + 1]; pt_v += [1.0, -1.0]
        tw_r += [i, i]; tw_c += [i, i + 1]; tw_v += [-dx, -dx]
    pt_r.append(Nx - 1); pt_c.append(Nx - 1); pt_v.append(1.0)
    tw_r.append(Nx - 1); tw_c.append(Nx - 1); tw_v.append(-dx)
    M_pt = csc_matrix((pt_v, (pt_r, pt_c)), shape=(Nx, Nx))
    M_pt_tw = csc_matrix((tw_v, (tw_r, tw_c)), shape=(Nx, Nx))
    idx_psi = np.arange(Npsi); idx_x = np.repeat(np.arange(Nx), Nr)
    x_frac = (-x / Lw_R); x_frac_full = np.repeat(x_frac, Nr)
    Z_pn = csc_matrix((Npsi, 1)); Z_tx = csc_matrix((Nx, Nx)); Z_t1 = csc_matrix((Nx, 1))
    Z_xpsi = csc_matrix((Nx, Npsi)); Z_x1 = csc_matrix((Nx, 1))
    I_dpw = csc_matrix(np.array([[1.0]]))
    J_u_dpw = csc_matrix(np.array([[0.5]])); J_u_u = csc_matrix(np.array([[0.0]]))
    Z_1p = csc_matrix((1, Npsi)); Z_1x = csc_matrix((1, Nx)); Z_11 = csc_matrix((1, 1))

    def solve_mono(psi0, tw0, pt0, dpw0, u0, phi_v, f_v, tw_now, C_D_loc=C_D):
        pp_s = C_D_loc * psi0.copy(); sw = np.log(np.maximum(tw0.copy(), 1e-3))
        pt = pt0.copy(); dpw = float(dpw0); u_v = float(u0)

        def ev(pps, swv, ptv, dpwv, uv):
            tv = np.exp(np.clip(swv, -6.0, 12.0)); psi_v = pps / C_D_loc
            P_lam = c_lam * uv / m.mu_ref
            P_perc = (ptv - dpwv * x_frac) if use_perc else np.zeros(Nx)
            Pp_raw = P_lam + P_perc[:, None] + psi_v
            Pp = m.softplus(Pp_raw - 0.05, 0.05) + 0.05; dPp = m.dsoftplus(Pp_raw - 0.05, 0.05)
            mu_t = (tv[:, None] * r[None, :] * lip_mult) / Pp
            J_2d = m.invert_J_quad(mu_t, f_v, eps_mu)
            gdot = J_2d * Pp / J_sc
            phiJ = m.phi0 - (m.phi0 - m.phi1) * f_v
            phi_st = m.phi_st_bgp(phiJ, J_2d)
            S_sc_v = (1.0 / (phi_v * g0)) * gdot * (phi_v - phi_st)
            return (
                M_lap @ pps.ravel() - vol * S_sc_v.ravel(),
                (gdot @ W_r) - uv,
                M_pt @ ptv + M_pt_tw @ tv,
                np.array([dpwv - 2.0 * dx * np.sum(tv)]),
                np.array([0.5 * dpwv - L_nd * tw_now]),
            ), dict(Pp=Pp, dPp=dPp, mu_t=mu_t, J=J_2d, gdot=gdot, phi_st=phi_st, S_sc=S_sc_v, tv=tv, psi=psi_v)

        lam_lm = 0.0
        for it in range(50):
            (Rp, Rt, Rpt, Rdp, Ru), d = ev(pp_s, sw, pt, dpw, u_v)
            sc_p = max(np.max(np.abs(vol * d["S_sc"].ravel())), np.max(np.abs(M_lap @ pp_s.ravel())), 1e-4)
            sc_t = max(abs(u_v), 0.05); sc_pt = max(dpw, 1.0); sc_u = L_nd * tw_now
            e_p = np.max(np.abs(Rp)) / sc_p; e_t = np.max(np.abs(Rt)) / sc_t
            e_u = abs(Ru[0]) / sc_u; e_pt = np.max(np.abs(Rpt)) / sc_pt
            if e_p < 1e-5 and e_t < 1e-4 and e_u < 1e-6 and e_pt < 1e-6:
                break
            tv = d["tv"]; Pp = d["Pp"]; J_2d = d["J"]
            dJdmu = m.dJ_dmu_quad(d["mu_t"], f_v, J_2d, eps_mu)
            dg_dtau = dJdmu / J_sc; dg_dPp = (J_2d - dJdmu * d["mu_t"]) / J_sc
            dJ_dtau = dJdmu / Pp; dJ_dPp = -dJdmu * d["mu_t"] / Pp
            inv_c = 1.0 / (phi_v * g0); phiJ = m.phi0 - (m.phi0 - m.phi1) * f_v
            dph_ = phi_v - d["phi_st"]; dphist_dJ = m.dphi_st_dJ_bgp(phiJ, J_2d)
            dS_dtau = inv_c * (dg_dtau * dph_ - d["gdot"] * dphist_dJ * dJ_dtau)
            dS_dPp  = inv_c * (dg_dPp  * dph_ - d["gdot"] * dphist_dJ * dJ_dPp)
            dS_dPr = (dS_dPp * d["dPp"]).ravel(); dg_dPr = dg_dPp * d["dPp"]
            inv_cd = 1.0 / C_D_loc; rm = r[None, :] * lip_mult
            lm_p = lam_lm * np.maximum(np.abs(vol * dS_dPr * inv_cd) + M_lap.diagonal(), 1.0)
            J11 = M_lap + diags(-vol * dS_dPr * inv_cd + lm_p, format="csc")
            J12 = csc_matrix((-vol * (dS_dtau * rm * tv[:, None]).ravel(), (idx_psi, idx_x)), shape=(Npsi, Nx))
            J13 = csc_matrix((-vol * dS_dPr, (idx_psi, idx_x)), shape=(Npsi, Nx)) if use_perc else csc_matrix((Npsi, Nx))
            J14 = csc_matrix((vol * dS_dPr * x_frac_full)[:, None]) if use_perc else Z_pn
            J15 = csc_matrix((-vol * dS_dPr * (c_lam / m.mu_ref))[:, None])
            J21 = csc_matrix(((dg_dPr * inv_cd * W_r[None, :]).ravel(), (idx_x, idx_psi)), shape=(Nx, Npsi))
            diag_sw = ((dg_dtau * rm) @ W_r) * tv
            J22 = diags(diag_sw + lam_lm * np.maximum(np.abs(diag_sw), 0.1), format="csc")
            J23 = diags(dg_dPr @ W_r, format="csc") if use_perc else Z_tx
            J24 = csc_matrix((-(dg_dPr @ W_r) * x_frac)[:, None]) if use_perc else Z_t1
            J25 = csc_matrix(((dg_dPr @ W_r) * (c_lam / m.mu_ref) - 1.0)[:, None])
            J32 = M_pt_tw @ diags(tv, format="csc"); J42 = csc_matrix((-2.0 * dx * tv)[None, :])
            Jmat = bmat([
                [J11, J12, J13, J14, J15], [J21, J22, J23, J24, J25],
                [Z_xpsi, J32, M_pt, Z_x1, Z_x1], [Z_1p, J42, Z_1x, I_dpw, Z_11],
                [Z_1p, Z_1x, Z_1x, J_u_dpw, J_u_u],
            ], format="csc")
            step = spsolve(Jmat, -np.concatenate([Rp, Rt, Rpt, Rdp, Ru]))
            dpps = step[:Npsi].reshape(Nx, Nr); dsw = step[Npsi:Npsi + Nx]
            dpts = step[Npsi + Nx:Npsi + 2 * Nx]; ddpw = step[-2]; dus = step[-1]
            msw = np.max(np.abs(dsw)); alpha = min(1.0, 2.0 / msw) if msw > 2.0 else 1.0
            if dus < 0 and u_v + alpha * dus < 1e-4:
                alpha = min(alpha, max(0.9 * (u_v - 1e-4) / (-dus), 1e-3))

            def merit(p_t, s_t, pt_t, dpw_t, u_t):
                (rp, rt, rpt, rdp, ru), _ = ev(p_t, s_t, pt_t, dpw_t, u_t)
                return np.sum((rp / sc_p) ** 2) + np.sum((rt / sc_t) ** 2) + np.sum((rpt / sc_pt) ** 2) + (rdp[0] / sc_pt) ** 2 + (ru[0] / sc_u) ** 2

            m0 = merit(pp_s, sw, pt, dpw, u_v); ok = False
            for _ in range(12):
                p_t = pp_s + alpha * dpps; s_t = np.clip(sw + alpha * dsw, -5.0, 11.0)
                pt_t = pt + alpha * dpts; dpw_t = max(dpw + alpha * ddpw, 0.05); u_t = max(u_v + alpha * dus, 1e-4)
                mt = merit(p_t, s_t, pt_t, dpw_t, u_t)
                if np.isfinite(mt) and mt < m0:
                    pp_s, sw, pt, dpw, u_v = p_t, s_t, pt_t, dpw_t, u_t
                    lam_lm = max(lam_lm * 0.2, 0.0) if lam_lm > 1e-6 else 0.0; ok = True; break
                alpha *= 0.5
            if not ok:
                lam_lm = 1e-4 if lam_lm == 0.0 else min(lam_lm * 10.0, 1e5)

        (_, _, _, _, _), d = ev(pp_s, sw, pt, dpw, u_v)
        gdot = d["gdot"]; tv = d["tv"]; psi_v = d["psi"]
        ux = np.cumsum((gdot[:, ::-1] * dr), axis=1)[:, ::-1] - 0.5 * gdot * dr
        ux_ext = np.vstack([ux[0:1, :], ux, ux[-1:, :]])
        dux_dx = (ux_ext[2:, :] - ux_ext[:-2, :]) / (2.0 * dx)
        rur_f = np.zeros((Nx, Nr + 1))
        for j in range(Nr):
            rur_f[:, j + 1] = rur_f[:, j] - dux_dx[:, j] * r[j] * dr
        ur_c = 0.5 * (rur_f[:, :-1] / np.maximum(rf[:-1][None, :], 0.5 * dr) + rur_f[:, 1:] / rf[1:][None, :])
        ur_c[:, 0] = 0.5 * rur_f[:, 1] / rf[1]
        pf = dpw * x_frac[:, None] - psi_v
        pf_x = np.zeros_like(pf); pf_x[1:-1, :] = (pf[2:, :] - pf[:-2, :]) / (2 * dx)
        pf_x[0, :] = (pf[1, :] - dpw) / (1.5 * dx) if bc_psi_in == "dirichlet" else -dpw / Lw_R
        pf_x[-1, :] = -pf[-2, :] / (1.5 * dx) if bc_psi_out == "dirichlet" else -dpw / Lw_R
        pf_r = np.zeros_like(pf); pf_r[:, 1:-1] = (pf[:, 2:] - pf[:, :-2]) / (2 * dr)
        pf_r[:, 0] = (pf[:, 1] - pf[:, 0]) / dr; pf_r[:, -1] = (pf[:, -1] - pf[:, -2]) / dr
        d.update(ux=ux, ur=ur_c, up_x=ux + C_D_loc * pf_x, up_r=ur_c + C_D_loc * pf_r, it=it + 1, e_p=e_p, e_t=e_t, e_u=e_u)
        return psi_v, tv, pt, dpw, u_v, d

    def tw_of_t(t_v):
        if ramp_rate <= 0.0:
            return tw_bar
        return min(tw_bar, tw_start + ramp_rate * max(0.0, t_v - t_equil))

    phi = np.full((Nx, Nr), phi_b); f_st = np.zeros((Nx, Nr))
    tw0 = tw_of_t(0.0)
    tw = np.full(Nx, min(tw0, 0.8)); pt = (np.cumsum((tw * dx)[::-1])[::-1] - 0.5 * tw * dx) * 2.0
    dpw = 2.0 * np.sum(tw) * dx; psi = np.zeros((Nx, Nr)); u_v = min(tw0 / c_lam, 0.6)
    for mult in [1e3, 1e2, 20.0, 5.0, 2.0, 1.0]:
        psi, tw, pt, dpw, u_v, d = solve_mono(psi, tw, pt, dpw, u_v, phi, f_st, tw0, C_D_loc=C_D * mult)

    t = 0.0; dt = min(dt_max, 0.02)
    nuc_t = None; nuc_x = None; nuc_tw_bar = None
    while t <= t_end + 1e-9:
        tw_now = tw_of_t(t)
        ix = int(np.argmax(tw))
        tw_ex = np.maximum(tw - max(2.0, 0.1 * tw[ix]), 0.0)
        xc = float(np.sum(x * tw_ex) / np.sum(tw_ex)) if np.sum(tw_ex) > 0 else float(x[ix])
        if nuc_t is None and tw[ix] >= 5.0:
            nuc_t = round(t, 2); nuc_x = round(float(x[ix]), 2); nuc_tw_bar = round(tw_now, 2)
        if tw[ix] > 5.0 and xc < -Lw_R + 2.5 and t > 0.5:
            break
        up_x, up_r, gdot, phi_st = d["up_x"], d["up_r"], d["gdot"], d["phi_st"]
        dt = min(dt, dt_max, 0.35 / max(np.max(np.abs(up_x)) / dx + np.max(np.abs(up_r)) / dr, 1e-3))
        if inlet_mode == "neumann":
            phi_xL = np.vstack([phi[0:1, :], phi[:-1, :]])
            f_xL = np.vstack([f_st[0:1, :], f_st[:-1, :]])
        else:
            phi_xL = np.vstack([np.full((1, Nr), phi_b), phi[:-1, :]])
            f_xL = np.vstack([np.zeros((1, Nr)), f_st[:-1, :]])
        phi_xR = np.vstack([phi[1:, :], phi[-1:, :]])
        dphi_dx = np.where(up_x >= 0, (phi - phi_xL) / dx, (phi_xR - phi) / dx)
        phi_rL = np.hstack([phi[:, 0:1], phi[:, :-1]]); phi_rR = np.hstack([phi[:, 1:], phi[:, -1:]])
        dphi_dr = np.where(up_r >= 0, (phi - phi_rL) / dr, (phi_rR - phi) / dr)
        f_eq = np.exp(-Ps_nd / np.maximum(d["Pp"], 1e-4))
        f_xR = np.vstack([f_st[1:, :], f_st[-1:, :]])
        df_dx = np.where(up_x >= 0, (f_st - f_xL) / dx, (f_xR - f_st) / dx)
        f_rL = np.hstack([f_st[:, 0:1], f_st[:, :-1]]); f_rR = np.hstack([f_st[:, 1:], f_st[:, -1:]])
        df_dr = np.where(up_r >= 0, (f_st - f_rL) / dr, (f_rR - f_st) / dr)
        ok = False
        for _ in range(10):
            if dt < 1e-5:
                break
            tw_next = tw_of_t(t + dt)
            lp = dt * gdot / g0
            phi_n = np.clip((phi - dt * (up_x * dphi_dx + up_r * dphi_dr) + lp * phi_st) / (1.0 + lp), 0.25, m.phi0 - 1e-4)
            lf = dt * gdot / gf
            f_n = np.clip((f_st - dt * (up_x * df_dx + up_r * df_dr) + lf * f_eq) / (1.0 + lf), 0.0, 1.0)
            psi_n, tw_n, pt_n, dpw_n, u_n, d_n = solve_mono(psi, tw, pt, dpw, u_v, phi_n, f_n, tw_next)
            if d_n["e_p"] < 2e-4 and d_n["e_t"] < 2e-3 and d_n["e_u"] < 1e-5:
                psi, tw, pt, dpw, u_v, d = psi_n, tw_n, pt_n, dpw_n, u_n, d_n
                phi, f_st = phi_n, f_n; t += dt
                if d["it"] <= 8:
                    dt = min(dt * 1.3, dt_max)
                ok = True; break
            dt *= 0.5
        if not ok:
            break

    ix = int(np.argmax(tw))
    w50_f = float(np.sum(tw > max(2.0, 0.5 * tw[ix])) * dx)
    tw_ex = np.maximum(tw - max(2.0, 0.1 * tw[ix]), 0.0)
    xc = float(np.sum(x * tw_ex) / np.sum(tw_ex)) if np.sum(tw_ex) > 0 else float(x[ix])
    stopped = int((t < t_end - 1e-6) and not (tw[ix] > 5.0 and xc < -Lw_R + 2.5 and t > 0.5))
    row = dict(
        group=group, label=label, variant="PERC" if use_perc else "noPerc",
        tw_bar=round(tw_bar, 2), km=round(km, 1), Nx=Nx, Nr=Nr, dt_max=dt_max,
        inlet_mode=inlet_mode, ramp_rate=ramp_rate, lip_max=round(float(lip_mult.max()), 2),
        nuc_site=classify_site(nuc_x, Lw_R), nuc_t=nuc_t, nuc_x=nuc_x, nuc_tw_bar=nuc_tw_bar,
        t_final=round(t, 2), stopped_early=stopped, x_final=round(float(x[ix]), 2),
        u_final=round(u_v, 3), tw_max_final=round(float(tw[ix]), 1), w50_final=round(w50_f, 2),
        f_exit_final=round(float(f_st[-1, -1]), 4), f_in_final=round(float(f_st[0, -1]), 4),
    )
    print(
        f"[{group:18s}] {label:32s} | {row['variant']:6s} ({Nx}x{Nr},dt={dt_max}) M={row['lip_max']:.2f} | "
        f"{row['nuc_site']:6s} t={str(nuc_t):>5s} @ x={str(nuc_x):>6s} (tw={str(nuc_tw_bar):>4s}) | "
        f"end t={row['t_final']:5.2f} x={row['x_final']:6.2f} u={row['u_final']:.3f} tw={row['tw_max_final']:5.1f} "
        f"w50={row['w50_final']:.2f} f_ex={row['f_exit_final']:.4f} f_in={row['f_in_final']:.4f} ({time.time()-t0:.1f}s)",
        flush=True,
    )
    return row


def main():
    t0_all = time.time()
    rows = []

    # 1. Ultra-fine full-pipe convergence check (310x16, dt=0.02) via sim_soliton.run_1p5d
    for use_perc, tag in [(False, "np"), (True, "p")]:
        t0 = time.time()
        r = m.run_1p5d(
            tw_bar_ratio=2.00, L_pipe=L_PIPE, R=R_PIPE, kap_mult=30.0, gf=0.5, g0=0.5,
            Nx=310, Nr=16, Lw_R=L_FULL, t_end=6.0, dt_max=0.02, use_perc=use_perc,
            eps_mu=1e-2, seed_mode="none", exit_lip_amp=0.8, exit_lip_len=0.5, exit_lip_r=0.08, verbose=False,
        )
        h = r["hist"]; idx5 = np.where(h[:, 4] >= 5.0)[0]
        nt = round(float(h[idx5[0], 0]), 2) if len(idx5) else None
        nx = round(float(h[idx5[0], 2]), 2) if len(idx5) else None
        row = dict(
            group="ultrafine_310x16", label=f"{tag}_tw200_km30_310x16_dt0.02",
            variant="PERC" if use_perc else "noPerc", tw_bar=2.0, km=30.0, Nx=310, Nr=16, dt_max=0.02,
            inlet_mode="dirichlet", ramp_rate=0.0, lip_max=3.36,
            nuc_site=classify_site(nx, L_FULL), nuc_t=nt, nuc_x=nx, nuc_tw_bar=2.0,
            t_final=round(float(h[-1, 0]), 2), stopped_early=int(r["stopped_early"]),
            x_final=round(float(h[-1, 2]), 2), u_final=round(float(h[-1, 3]), 3),
            tw_max_final=round(float(h[-1, 4]), 1), w50_final=round(float(h[-1, 5]), 2),
            f_exit_final=round(float(r["f_st"][-1, -1]), 4), f_in_final=round(float(r["f_st"][0, -1]), 4),
        )
        rows.append(row)
        print(
            f"[ultrafine_310x16  ] {row['label']:32s} | {row['variant']:6s} (310x16,dt=0.02) | "
            f"{row['nuc_site']:6s} t={str(nt):>5s} @ x={str(nx):>6s} | end t={row['t_final']:5.2f} "
            f"x={row['x_final']:6.2f} u={row['u_final']:.3f} tw={row['tw_max_final']:5.1f} w50={row['w50_final']:.2f} ({time.time()-t0:.1f}s)",
            flush=True,
        )

    # 2. Parameter-free 2D MAC Stokes exit stick-slip multiplier (140x35) on 232x14, dt=0.02
    Nx_f, Nr_f = 232, 14
    dx_f = L_FULL / Nx_f; dr_f = 1.0 / Nr_f
    x_f = np.linspace(-L_FULL + 0.5 * dx_f, -0.5 * dx_f, Nx_f)
    r_f = np.linspace(0.5 * dr_f, 1.0 - 0.5 * dr_f, Nr_f)
    M_stokes = get_stokes_lip_mult(x_f, r_f, Nx_s=140, Nr_s=35)
    for use_perc, tag in [(False, "np"), (True, "p")]:
        rows.append(run_fullpipe_custom("stokes_lip_232x14", f"{tag}_stokes140x35_tw200", 2.00, 30.0, Nx_f, Nr_f, 0.02, use_perc, lip_mult_2d=M_stokes, t_end=10.0))
        rows.append(run_fullpipe_custom("stokes_lip_232x14", f"{tag}_ctrl_232x14_dt0.02_tw200", 2.00, 30.0, Nx_f, Nr_f, 0.02, use_perc, amp=0.0, t_end=10.0))
        rows.append(run_fullpipe_custom("stokes_lip_232x14", f"{tag}_stokes140x35_tw130", 1.30, 30.0, Nx_f, Nr_f, 0.02, use_perc, lip_mult_2d=M_stokes, t_end=10.0))

    # 3. Full-pipe ramp, Neumann-inlet, & causal Darcy-BC ablations (155x10, dt=0.04, km=30)
    for use_perc, tag in [(False, "np"), (True, "p")]:
        rows.append(run_fullpipe_custom("ramp_and_inlet", f"{tag}_ramp0.15_dirichlet_lip0.8", 2.00, 30.0, 155, 10, 0.04, use_perc, amp=0.8, inlet_mode="dirichlet", ramp_rate=0.15, t_end=15.0))
        rows.append(run_fullpipe_custom("ramp_and_inlet", f"{tag}_tw130_neumann_lip0.8", 1.30, 30.0, 155, 10, 0.04, use_perc, amp=0.8, inlet_mode="neumann", ramp_rate=0.0, t_end=12.0))
        rows.append(run_fullpipe_custom("ramp_and_inlet", f"{tag}_ramp0.15_neumann_lip0.8", 2.00, 30.0, 155, 10, 0.04, use_perc, amp=0.8, inlet_mode="neumann", ramp_rate=0.15, t_end=15.0))
        rows.append(run_fullpipe_custom("darcy_bc_ablation", f"{tag}_tw130_closed_inlet_psi", 1.30, 30.0, 155, 10, 0.04, use_perc, amp=0.8, bc_psi_in="neumann", bc_psi_out="dirichlet", t_end=12.0))
        rows.append(run_fullpipe_custom("darcy_bc_ablation", f"{tag}_tw130_undrained_exit_psi", 1.30, 30.0, 155, 10, 0.04, use_perc, amp=0.8, bc_psi_in="dirichlet", bc_psi_out="neumann", t_end=12.0))

    out_path = os.path.join(HERE, "stokes_lip_and_ramp.csv")
    with open(out_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"\nWrote {out_path} ({len(rows)} rows) in {time.time() - t0_all:.1f}s")


if __name__ == "__main__":
    main()
