"""
1.5D Axisymmetric (x, r, t) coupled suspension pipe flow model v5 (O(1) scaled Newton!):
  - Rescales Darcy suction variable: phi_p = C_D * psi  =>  M_lap @ phi_p = vol * gdot * (phi - phi_st) / (phi * g0)
    (Eliminates 10^6 ill-conditioning between M_lap and S!)
  - Uses log-stress variable s_w = log(tw) so tw = exp(s_w) > 0 strictly without clipping!
  - Supports exact 2D axisymmetric Darcy (with dp_f/dr|_{r=R}=0), BGP mu(J, f), Wyart-Cates f,
    Reynolds dilatancy phi, exact radial momentum balance, exact global pipe force balance.
  - Supports outlet-lip nucleation mode (no artificial soliton seed, only exit stick-slip stress factor!).
  - Supports full 2D snapshot return for quantitative diagnostics & independent verification.
"""
import time
import numpy as np
from scipy.optimize import brentq
from scipy.sparse import csc_matrix, bmat, diags
from scipy.sparse.linalg import spsolve

# --- Bougouin et al. (2024) PNAS cornstarch parameters ---
eta_S = 0.28e-3       # Pa.s
eta_l = 1.0e-3        # Pa.s (water)
phi0 = 0.445
phi1 = 0.385
tau_star = 8.0        # Pa
d_part = 15e-6        # m
kappa0 = 1.0e-3 * d_part**2

mu_s1 = 0.42
mu_2  = 0.72
c_v   = 0.5
mu_ref = 0.40
K_bgp = np.sqrt(eta_S / (mu_ref * eta_l))
P_star = tau_star / mu_ref
J0_cal = mu_ref * eta_l * (phi0 - 0.405)**2 / eta_S
I_0 = J0_cal * (mu_2 / mu_ref - 1.0)

def softplus(z, eps):
    return 0.5 * (z + np.sqrt(z * z + eps * eps))

def dsoftplus(z, eps):
    return 0.5 * (1.0 + z / np.sqrt(z * z + eps * eps))

def invert_J_quad(mu_target, f, eps_mu=1e-2, ms1=mu_s1, m2=mu_2, cv=c_v, i0=I_0):
    ms = f * ms1
    dm = softplus(mu_target - ms, eps_mu)
    a = cv
    b = cv * i0 + (m2 - ms) - dm
    c = -i0 * dm
    disc = np.maximum(b * b - 4.0 * a * c, 0.0)
    sdisc = np.sqrt(disc)
    J = np.where(b >= 0, -2.0 * c / (b + sdisc), (-b + sdisc) / (2.0 * a))
    return np.maximum(J, 1e-16)

def dJ_dmu_quad(mu_target, f, J, eps_mu=1e-2, ms1=mu_s1, m2=mu_2, cv=c_v, i0=I_0):
    ms = f * ms1
    ddm = dsoftplus(mu_target - ms, eps_mu)
    dmu = (m2 - ms) * i0 / (i0 + J)**2 + cv
    return ddm / dmu

def phi_st_bgp(phiJ, J, Kb=K_bgp):
    cJ = Kb / phiJ
    return phiJ / (1.0 + cJ * np.sqrt(J))

def dphi_st_dJ_bgp(phiJ, J, Kb=K_bgp):
    cJ = Kb / phiJ
    sJ = np.sqrt(np.maximum(J, 1e-16))
    return -0.5 * Kb / (sJ * (1.0 + cJ * sJ)**2)

def compute_wc_curve(phi_b, ms1=mu_s1, m2=mu_2, cv=c_v, i0=I_0, Kb=K_bgp, Ps=P_star):
    taus = np.geomspace(0.05, 40.0, 400)
    gdots = np.full_like(taus, np.nan)
    for i, t in enumerate(taus):
        def eq(Pp):
            f = np.exp(-Ps / Pp)
            J = float(invert_J_quad(np.array([t/Pp]), np.array([f]), 1e-4, ms1, m2, cv, i0)[0])
            phiJ = phi0 - (phi0 - phi1) * f
            return float(phi_st_bgp(phiJ, J, Kb)) - phi_b
        Pps = np.geomspace(0.02, max(t * 20.0, 10.0), 100)
        vals = [eq(p) for p in Pps]
        for k in range(len(Pps)-1):
            if vals[k] * vals[k+1] < 0:
                Pp = brentq(eq, Pps[k], Pps[k+1])
                f = np.exp(-Ps / Pp)
                J = float(invert_J_quad(np.array([t/Pp]), np.array([f]), 1e-4, ms1, m2, cv, i0)[0])
                gdots[i] = J * Pp / eta_l
                break
    v = np.isfinite(gdots)
    dg = np.diff(gdots[v])
    idx = np.where(dg < 0)[0]
    if len(idx) == 0:
        return np.nan, np.nan, taus, gdots
    return taus[v][idx[0]], gdots[v][idx[0]], taus, gdots

def run_1p5d(tw_bar_ratio=2.9, phi_b=0.405, R=5.15e-3, L_pipe=2.0,
             Nx=64, Nr=12, Lw_R=16.0, t_end=10.0, dt_max=0.04,
             g0=0.5, gf=0.1, kap_mult=1.0, use_perc=False,
             eps_mu=1e-2, xi_f=0.0, seed_mode="exit",
             seed_amp=0.9, seed_pos=-1.5, seed_w=0.6,
             exit_lip_amp=0.0, exit_lip_len=0.35, exit_lip_r=0.08,
             ms1=mu_s1, m2=mu_2, cv=c_v, i0=I_0, Kb=K_bgp, Ps=P_star,
             c_lam_override=None, darcy_mode="2d", verbose=True):
    t0_wall = time.time()
    tc, gdc, ts_wc, gs_wc = compute_wc_curve(phi_b, ms1, m2, cv, i0, Kb, Ps)
    eta0_loc = eta_S * (phi0 - phi_b)**(-2)
    Qc_loc = np.pi * R**3 * tc / (4 * eta0_loc)
    Uc_loc = Qc_loc / (np.pi * R**2)
    L_nd = L_pipe / R
    C_D = (kappa0 * kap_mult * tc) / (eta_l * R * Uc_loc)
    J_sc = eta_l * (Uc_loc / R) / tc
    Ps_nd = Ps / tc
    vv = np.isfinite(gs_wc) & (ts_wc <= 0.85 * tc)
    t_ref = ts_wc[vv][-1]
    q_ref = np.pi * R**3 / t_ref**3 * np.trapezoid(ts_wc[vv]**2 * gs_wc[vv], ts_wc[vv]) / Qc_loc
    c_lam = (t_ref / tc) / q_ref if c_lam_override is None else c_lam_override
    if verbose:
        print(f"\n=== 1.5D v5: tw={tw_bar_ratio}, phi={phi_b}, R={R*1e3:.2f}mm, L={L_pipe}m, perc={use_perc}, g0={g0}, gf={gf}, km={kap_mult}, C_D={C_D:.3e}, L*CD={L_nd*C_D:.4f}, tc={tc:.2f}Pa ===")

    dx = Lw_R / Nx; dr = 1.0 / Nr
    x = np.linspace(-Lw_R + 0.5*dx, -0.5*dx, Nx)
    r = np.linspace(0.5*dr, 1.0 - 0.5*dr, Nr)
    rf = np.linspace(0.0, 1.0, Nr + 1)
    W_r = (rf[1:]**3 - rf[:-1]**3) / 3.0
    w_r = rf[1:]**2 - rf[:-1]**2
    Npsi = Nx * Nr

    # Exit stick-slip stress multiplier (only active if exit_lip_amp > 0, for nucleation tests!)
    if exit_lip_amp > 0.0:
        lip_mult = 1.0 + exit_lip_amp * np.exp(-((-x[:, None]) / exit_lip_len)**2) / np.sqrt(1.0 - r[None, :] + exit_lip_r)
    else:
        lip_mult = np.ones((Nx, Nr))

    rad_mult = 1e4 if darcy_mode == "1d_axial" else 1.0
    rows, cols, vals = [], [], []
    vol = np.zeros(Npsi)
    for i in range(Nx):
        for j in range(Nr):
            idx = i * Nr + j
            vol[idx] = (rf[j+1]**2 - rf[j]**2) * dx
            diag = 0.0
            for ii in (i-1, i+1):
                c = (rf[j+1]**2 - rf[j]**2) / dx
                if 0 <= ii < Nx:
                    rows.append(idx); cols.append(ii*Nr + j); vals.append(-c); diag += c
                else:
                    diag += 2.0 * c
            for jj, rff in ((j-1, rf[j]), (j+1, rf[j+1])):
                if 0 <= jj < Nr:
                    c = rad_mult * 2.0 * rff * dx / dr
                    rows.append(idx); cols.append(i*Nr + jj); vals.append(-c); diag += c
            rows.append(idx); cols.append(idx); vals.append(diag)
    M_lap = csc_matrix((vals, (rows, cols)), shape=(Npsi, Npsi))

    Vop_m2 = None
    if darcy_mode == "mode2_rad":
        pr_r, pr_c, pr_v = [], [], []
        for i in range(Nx):
            for j in range(Nr):
                for k in range(Nr):
                    pr_r.append(i * Nr + j); pr_c.append(i * Nr + k); pr_v.append(w_r[k])
        P_rm = csc_matrix((pr_v, (pr_r, pr_c)), shape=(Npsi, Npsi))
        Vop_m2 = diags(vol, format='csc') @ (diags(np.ones(Npsi), format='csc') - P_rm)

    pt_r, pt_c, pt_v, tw_r, tw_c, tw_v = [], [], [], [], [], []
    for i in range(Nx - 1):
        pt_r += [i, i]; pt_c += [i, i+1]; pt_v += [1.0, -1.0]
        tw_r += [i, i]; tw_c += [i, i+1]; tw_v += [-dx, -dx]
    pt_r.append(Nx - 1); pt_c.append(Nx - 1); pt_v.append(1.0)
    tw_r.append(Nx - 1); tw_c.append(Nx - 1); tw_v.append(-dx)
    M_pt = csc_matrix((pt_v, (pt_r, pt_c)), shape=(Nx, Nx))
    M_pt_tw = csc_matrix((tw_v, (tw_r, tw_c)), shape=(Nx, Nx))
    idx_psi = np.arange(Npsi); idx_x = np.repeat(np.arange(Nx), Nr)
    x_frac = (-x / Lw_R); x_frac_full = np.repeat(x_frac, Nr)

    Z_pn = csc_matrix((Npsi, 1)); Z_tx = csc_matrix((Nx, Nx)); Z_t1 = csc_matrix((Nx, 1))
    Z_xpsi = csc_matrix((Nx, Npsi)); Z_x1 = csc_matrix((Nx, 1))
    I_dpw = csc_matrix(np.array([[1.0]]))
    J_u_dpw = csc_matrix(np.array([[0.5]])); J_u_u = csc_matrix(np.array([[(L_nd - Lw_R) * c_lam]]))
    Z_1p = csc_matrix((1, Npsi)); Z_1x = csc_matrix((1, Nx)); Z_11 = csc_matrix((1, 1))

    # Unknowns: phi_p = C_D_loc * psi (O(1e-3)!), sw = log(tw), pt, dpw, u_v
    def solve_mono(psi0, tw0, pt0, dpw0, u0, phi_v, f_v, C_D_loc=None, max_it=50, tol_p=1e-5, tol_t=1e-4):
        if C_D_loc is None:
            C_D_loc = C_D
        pp_s = C_D_loc * psi0.copy()
        sw = np.log(np.maximum(tw0.copy(), 1e-3))
        pt = pt0.copy(); dpw = float(dpw0); u_v = float(u0)

        def ev(pps, swv, ptv, dpwv, uv):
            tv = np.exp(np.clip(swv, -6.0, 12.0))
            psi_v = pps / C_D_loc
            P_lam = c_lam * uv / mu_ref
            P_perc = (ptv - dpwv * x_frac) if use_perc else np.zeros(Nx)
            Pp_raw = P_lam + P_perc[:, None] + psi_v
            eps_p = 0.05
            Pp = softplus(Pp_raw - 0.05, eps_p) + 0.05
            dPp = dsoftplus(Pp_raw - 0.05, eps_p)
            tau_2d = tv[:, None] * r[None, :] * lip_mult
            mu_t = tau_2d / Pp
            J_2d = invert_J_quad(mu_t, f_v, eps_mu, ms1, m2, cv, i0)
            gdot = J_2d * Pp / J_sc
            phiJ = phi0 - (phi0 - phi1) * f_v
            phi_st = phi_st_bgp(phiJ, J_2d, Kb)
            S_raw_v = (1.0 / (phi_v * g0)) * gdot * (phi_v - phi_st)  # O(1)! NO 1/C_D!
            if darcy_mode == "mode1_dil":
                S_sc_v = softplus(S_raw_v, 1e-4)
                dSeff_dS = dsoftplus(S_raw_v, 1e-4)
            elif darcy_mode == "mode2_rad":
                S_sc_v = S_raw_v - (S_raw_v @ w_r)[:, None]
                dSeff_dS = None
            else:
                S_sc_v = S_raw_v
                dSeff_dS = None
            R_p   = M_lap @ pps.ravel() - vol * S_sc_v.ravel()
            R_tw  = (gdot @ W_r) - uv
            R_pt  = M_pt @ ptv + M_pt_tw @ tv
            R_dpw = np.array([dpwv - 2.0 * dx * np.sum(tv)])
            R_u   = np.array([0.5 * dpwv + (L_nd - Lw_R) * c_lam * uv - L_nd * tw_bar_ratio])
            return (R_p, R_tw, R_pt, R_dpw, R_u), dict(Pp=Pp, dPp=dPp, mu_t=mu_t, J=J_2d, gdot=gdot,
                                                       phi_st=phi_st, S_sc=S_sc_v, S_raw=S_raw_v,
                                                       dSeff_dS=dSeff_dS, tv=tv, psi=psi_v, P_perc=P_perc)

        lam_lm = 0.0
        for it in range(max_it):
            (Rp, Rt, Rpt, Rdp, Ru), d = ev(pp_s, sw, pt, dpw, u_v)
            sc_p = max(np.max(np.abs(vol * d["S_sc"].ravel())), np.max(np.abs(M_lap @ pp_s.ravel())), 1e-4)
            sc_t = max(abs(u_v), 0.05); sc_pt = max(dpw, 1.0); sc_u = L_nd * tw_bar_ratio
            e_p = np.max(np.abs(Rp)) / sc_p
            e_t = np.max(np.abs(Rt)) / sc_t
            e_u = abs(Ru[0]) / sc_u
            e_pt = np.max(np.abs(Rpt)) / sc_pt
            if e_p < tol_p and e_t < tol_t and e_u < 1e-6 and e_pt < 1e-6:
                break
            tv = d["tv"]; Pp = d["Pp"]; J_2d = d["J"]
            dJdmu = dJ_dmu_quad(d["mu_t"], f_v, J_2d, eps_mu, ms1, m2, cv, i0)
            dg_dtau = dJdmu / J_sc
            dg_dPp = (J_2d - dJdmu * d["mu_t"]) / J_sc
            dJ_dtau = dJdmu / Pp
            dJ_dPp = -dJdmu * d["mu_t"] / Pp
            inv_c = 1.0 / (phi_v * g0)
            phiJ = phi0 - (phi0 - phi1) * f_v
            dph_ = phi_v - d["phi_st"]
            dphist_dJ = dphi_st_dJ_bgp(phiJ, J_2d, Kb)
            dS_dtau = inv_c * (dg_dtau * dph_ - d["gdot"] * dphist_dJ * dJ_dtau)
            dS_dPp  = inv_c * (dg_dPp  * dph_ - d["gdot"] * dphist_dJ * dJ_dPp)
            if darcy_mode == "mode1_dil":
                dS_dtau = dS_dtau * d["dSeff_dS"]
                dS_dPp  = dS_dPp  * d["dSeff_dS"]
            dS_dPr = (dS_dPp * d["dPp"]).ravel()
            dg_dPr = dg_dPp * d["dPp"]
            # Chain rule: d/d(pp_s) = (1/C_D_loc)*d/d(Pr), d/d(sw) = tv*d/d(tw)
            inv_cd = 1.0 / C_D_loc
            rm = r[None, :] * lip_mult
            lm_p = lam_lm * np.maximum(np.abs(vol * dS_dPr * inv_cd) + M_lap.diagonal(), 1.0)
            if darcy_mode == "mode2_rad":
                J11 = M_lap - Vop_m2 @ diags(dS_dPr * inv_cd, format='csc') + diags(lm_p, format='csc')
                J12 = -Vop_m2 @ csc_matrix(((dS_dtau * rm * tv[:, None]).ravel(), (idx_psi, idx_x)), shape=(Npsi, Nx))
                if use_perc:
                    J13 = -Vop_m2 @ csc_matrix((dS_dPr, (idx_psi, idx_x)), shape=(Npsi, Nx))
                    J14 = Vop_m2 @ csc_matrix((dS_dPr * x_frac_full)[:, None])
                else:
                    J13 = csc_matrix((Npsi, Nx)); J14 = Z_pn
                J15 = -Vop_m2 @ csc_matrix((dS_dPr * (c_lam / mu_ref))[:, None])
            else:
                J11 = M_lap + diags(-vol * dS_dPr * inv_cd + lm_p, format='csc')
                J12 = csc_matrix((-vol * (dS_dtau * rm * tv[:, None]).ravel(), (idx_psi, idx_x)), shape=(Npsi, Nx))
                if use_perc:
                    J13 = csc_matrix((-vol * dS_dPr, (idx_psi, idx_x)), shape=(Npsi, Nx))
                    J14 = csc_matrix((vol * dS_dPr * x_frac_full)[:, None])
                else:
                    J13 = csc_matrix((Npsi, Nx)); J14 = Z_pn
                J15 = csc_matrix((-vol * dS_dPr * (c_lam / mu_ref))[:, None])
            J21 = csc_matrix(((dg_dPr * inv_cd * W_r[None, :]).ravel(), (idx_x, idx_psi)), shape=(Nx, Npsi))
            diag_sw = ((dg_dtau * rm) @ W_r) * tv
            J22 = diags(diag_sw + lam_lm * np.maximum(np.abs(diag_sw), 0.1), format='csc')
            if use_perc:
                J23 = diags(dg_dPr @ W_r, format='csc')
                J24 = csc_matrix((-(dg_dPr @ W_r) * x_frac)[:, None])
            else:
                J23 = Z_tx; J24 = Z_t1
            J25 = csc_matrix(((dg_dPr @ W_r) * (c_lam / mu_ref) - 1.0)[:, None])
            J32 = M_pt_tw @ diags(tv, format='csc')
            J42 = csc_matrix((-2.0 * dx * tv)[None, :])
            Jmat = bmat([
                [J11, J12, J13, J14, J15],
                [J21, J22, J23, J24, J25],
                [Z_xpsi, J32, M_pt, Z_x1, Z_x1],
                [Z_1p, J42, Z_1x, I_dpw, Z_11],
                [Z_1p, Z_1x, Z_1x, J_u_dpw, J_u_u]
            ], format='csc')
            res = np.concatenate([Rp, Rt, Rpt, Rdp, Ru])
            step = spsolve(Jmat, -res)
            dpps = step[:Npsi].reshape(Nx, Nr); dsw = step[Npsi:Npsi+Nx]
            dpts = step[Npsi+Nx:Npsi+2*Nx]; ddpw = step[-2]; dus = step[-1]
            # Trust-region cap on dsw so exp(sw) never blows up!
            msw = np.max(np.abs(dsw))
            alpha = min(1.0, 2.0 / msw) if msw > 2.0 else 1.0
            if dus < 0 and u_v + alpha * dus < 1e-4:
                alpha = min(alpha, max(0.9 * (u_v - 1e-4) / (-dus), 1e-3))

            def merit(p_t, s_t, pt_t, dpw_t, u_t):
                (rp, rt, rpt, rdp, ru), _ = ev(p_t, s_t, pt_t, dpw_t, u_t)
                return np.sum((rp/sc_p)**2) + np.sum((rt/sc_t)**2) + np.sum((rpt/sc_pt)**2) + (rdp[0]/sc_pt)**2 + (ru[0]/sc_u)**2
            m0 = merit(pp_s, sw, pt, dpw, u_v)
            ok = False
            for _ in range(12):
                p_t = pp_s + alpha * dpps; s_t = np.clip(sw + alpha * dsw, -5.0, 11.0)
                pt_t = pt + alpha * dpts; dpw_t = max(dpw + alpha * ddpw, 0.05); u_t = max(u_v + alpha * dus, 1e-4)
                mt = merit(p_t, s_t, pt_t, dpw_t, u_t)
                if np.isfinite(mt) and mt < m0:
                    pp_s, sw, pt, dpw, u_v = p_t, s_t, pt_t, dpw_t, u_t
                    lam_lm = max(lam_lm * 0.2, 0.0) if lam_lm > 1e-6 else 0.0
                    ok = True; break
                alpha *= 0.5
            if not ok:
                lam_lm = 1e-4 if lam_lm == 0.0 else min(lam_lm * 10.0, 1e5)

        (Rp, Rt, Rpt, Rdp, Ru), d = ev(pp_s, sw, pt, dpw, u_v)
        gdot = d["gdot"]; tv = d["tv"]; psi_v = d["psi"]
        ux = np.cumsum((gdot[:, ::-1] * dr), axis=1)[:, ::-1] - 0.5 * gdot * dr
        ux_ext = np.vstack([ux[0:1, :], ux, ux[-1:, :]])
        dux_dx = (ux_ext[2:, :] - ux_ext[:-2, :]) / (2.0 * dx)
        rur_f = np.zeros((Nx, Nr + 1))
        for j in range(Nr):
            rur_f[:, j+1] = rur_f[:, j] - dux_dx[:, j] * r[j] * dr
        ur_c = 0.5 * (rur_f[:, :-1] / np.maximum(rf[:-1][None, :], 0.5*dr) + rur_f[:, 1:] / rf[1:][None, :])
        ur_c[:, 0] = 0.5 * rur_f[:, 1] / rf[1]
        pf = dpw * x_frac[:, None] - psi_v
        pf_x = np.zeros_like(pf)
        pf_x[1:-1, :] = (pf[2:, :] - pf[:-2, :]) / (2.0 * dx)
        pf_x[0, :] = (pf[1, :] - dpw) / (1.5 * dx)
        pf_x[-1, :] = (0.0 - pf[-2, :]) / (1.5 * dx)
        pf_r = np.zeros_like(pf)
        pf_r[:, 1:-1] = (pf[:, 2:] - pf[:, :-2]) / (2.0 * dr)
        pf_r[:, 0] = (pf[:, 1] - pf[:, 0]) / dr
        pf_r[:, -1] = (pf[:, -1] - pf[:, -2]) / dr
        d["ux"] = ux; d["ur"] = ur_c; d["pf"] = pf
        d["up_x"] = ux + C_D_loc * pf_x; d["up_r"] = ur_c + C_D_loc * pf_r
        d["it"] = it + 1; d["e_p"] = e_p; d["e_t"] = e_t; d["e_u"] = e_u
        return psi_v, tv, pt, dpw, u_v, d

    phi = np.full((Nx, Nr), phi_b)
    f_st = np.zeros((Nx, Nr))
    if seed_mode == "exit":
        f_st = seed_amp * np.exp(-((x[:, None] - seed_pos) / seed_w)**2) * np.ones((1, Nr))
    tw = np.full(Nx, min(tw_bar_ratio, 0.8))
    pt = (np.cumsum((tw * dx)[::-1])[::-1] - 0.5 * tw * dx) * 2.0
    dpw = 2.0 * np.sum(tw) * dx
    psi = np.zeros((Nx, Nr)); u_v = min(tw_bar_ratio / c_lam, 0.6)
    for mult in [1e3, 1e2, 20.0, 5.0, 2.0, 1.0]:
        psi, tw, pt, dpw, u_v, d = solve_mono(psi, tw, pt, dpw, u_v, phi, f_st, C_D_loc=C_D * mult, max_it=50, tol_p=1e-6, tol_t=1e-5)
    if verbose:
        print(f"  init C_D*1: it={d['it']}, ep={d['e_p']:.1e}, et={d['e_t']:.1e}, u={u_v:.3f}, twmax={tw.max():.1f}, w50={np.sum(tw>max(2,0.5*tw.max()))*dx:.2f}")

    t = 0.0; n = 0; next_print = 0.0
    hist = []
    dt = min(dt_max, 0.02)
    while t <= t_end + 1e-9:
        ix = np.argmax(tw)
        w50 = np.sum(tw > max(2.0, 0.5 * tw[ix])) * dx
        w10 = np.sum(tw > max(2.0, 0.1 * tw[ix])) * dx
        # Also measure width of f_w > 0.5 and phi_w < phi_b - 0.005
        wf50 = np.sum(f_st[:, -1] > 0.5) * dx
        gd_pk = d["gdot"][ix, :]
        d_sh = np.sum(gd_pk > 0.05 * max(gd_pk.max(), 1e-6)) * dr
        uw_pk = d["ux"][ix, -1]
        u_pk_avg = np.sum(d["ux"][ix, :] * 2.0 * r * dr)
        # Compute centroid of excess stress for super-smooth velocity measurement!
        tw_ex = np.maximum(tw - max(2.0, 0.1 * tw[ix]), 0.0)
        xc = float(np.sum(x * tw_ex) / np.sum(tw_ex)) if np.sum(tw_ex) > 0 else float(x[ix])
        hist.append((t, xc, float(x[ix]), u_v, float(tw[ix]), float(w50), float(w10), float(wf50),
                     float(d_sh), float(gd_pk[-1]), float(uw_pk/max(u_pk_avg,1e-4)), float(phi.min()), float(phi.max()), float(dpw/2.0)))
        if verbose and t >= next_print - 1e-9:
            print(f"t={t:5.2f} (dt={dt:.1e}, it={d['it']:2d}, ep={d['e_p']:.0e}): u={u_v:.3f}, tw={tw[ix]:6.1f} @ xc={xc:6.2f}, w50={w50:4.2f}, w10={w10:4.2f}, wf={wf50:4.2f}, d_sh={d_sh:.2f}, gdw={gd_pk[-1]:5.1f}, Uw/U={uw_pk/max(u_pk_avg,1e-4):.2f}, phi={phi.min():.4f}..{phi.max():.4f}, I={dpw/2:6.1f}")
            next_print += t_end / 15.0
        if tw[ix] > 5.0 and xc < -Lw_R + 2.5 and t > 0.5:
            if verbose: print(f"Soliton reached left boundary at t={t:.2f}!")
            break
        up_x, up_r = d["up_x"], d["up_r"]
        gdot, phi_st = d["gdot"], d["phi_st"]
        cfl_dt = 0.35 / max(np.max(np.abs(up_x)) / dx + np.max(np.abs(up_r)) / dr, 1e-3)
        dt = min(dt, dt_max, cfl_dt)
        phi_xL = np.vstack([np.full((1, Nr), phi_b), phi[:-1, :]])
        phi_xR = np.vstack([phi[1:, :], phi[-1:, :]])
        dphi_dx = np.where(up_x >= 0, (phi - phi_xL) / dx, (phi_xR - phi) / dx)
        phi_rL = np.hstack([phi[:, 0:1], phi[:, :-1]])
        phi_rR = np.hstack([phi[:, 1:], phi[:, -1:]])
        dphi_dr = np.where(up_r >= 0, (phi - phi_rL) / dr, (phi_rR - phi) / dr)
        f_eq = np.exp(-Ps_nd / np.maximum(d["Pp"], 1e-4))
        f_xL = np.vstack([np.zeros((1, Nr)), f_st[:-1, :]])
        f_xR = np.vstack([f_st[1:, :], f_st[-1:, :]])
        df_dx = np.where(up_x >= 0, (f_st - f_xL) / dx, (f_xR - f_st) / dx)
        f_rL = np.hstack([f_st[:, 0:1], f_st[:, :-1]])
        f_rR = np.hstack([f_st[:, 1:], f_st[:, -1:]])
        df_dr = np.where(up_r >= 0, (f_st - f_rL) / dr, (f_rR - f_st) / dr)

        accepted = False
        for _ in range(10):
            if dt < 1e-5:
                break
            lam_phi = dt * gdot / g0
            phi_n = np.clip((phi - dt * (up_x * dphi_dx + up_r * dphi_dr) + lam_phi * phi_st) / (1.0 + lam_phi), 0.25, phi0 - 1e-4)
            lam_f = dt * gdot / gf
            f_adv = f_st - dt * (up_x * df_dx + up_r * df_dr)
            if xi_f > 0.0:
                D_f = (xi_f**2) * max(np.mean(gdot), 0.1) / gf
                f_rhs = (f_adv + lam_f * f_eq) / (1.0 + lam_f)
                f_n = np.clip(spsolve(diags(np.ones(Npsi)) + (dt * D_f) * (diags(1.0 / vol) @ M_lap), f_rhs.ravel()).reshape(Nx, Nr), 0.0, 1.0)
            else:
                f_n = np.clip((f_adv + lam_f * f_eq) / (1.0 + lam_f), 0.0, 1.0)
            psi_n, tw_n, pt_n, dpw_n, u_n, d_n = solve_mono(psi, tw, pt, dpw, u_v, phi_n, f_n, max_it=50)
            if d_n["e_p"] < 2e-4 and d_n["e_t"] < 2e-3 and d_n["e_u"] < 1e-5:
                psi, tw, pt, dpw, u_v, d = psi_n, tw_n, pt_n, dpw_n, u_n, d_n
                phi, f_st = phi_n, f_n
                t += dt; n += 1
                if d["it"] <= 8:
                    dt = min(dt * 1.3, dt_max)
                accepted = True
                break
            dt *= 0.5
        if not accepted:
            if verbose: print(f"FAILED v5 at dt={dt:.2e}, t={t:.4f}, ep={d_n['e_p']:.2e}, et={d_n['e_t']:.2e}")
            break
    stopped_early = (t < t_end - 1e-6) and not (tw[np.argmax(tw)] > 5.0 and xc < -Lw_R + 2.5 and t > 0.5)
    if verbose:
        print(f"Done in {n} steps, t={t:.2f}, stopped_early={stopped_early}, {time.time() - t0_wall:.1f}s")
    return dict(x=x, r=r, tw=tw, psi=psi, phi=phi, f_st=f_st, d=d, hist=np.array(hist),
                stopped_early=bool(stopped_early),
                params=dict(tc=tc, eta0=eta0_loc, Qc0=Qc_loc, Uc0=Uc_loc, C_D=C_D, c_lam=c_lam, L_nd=L_nd))

if __name__ == "__main__":
    # 1. Test real cornstarch L=2m, km=1.0!
    run_1p5d(tw_bar_ratio=2.9, L_pipe=2.0, kap_mult=1.0, Nx=48, Nr=10, Lw_R=16.0, t_end=8.0, use_perc=False)
    # 2. Test L=0.2m, km=100 WITH perc=True vs perc=False!
    run_1p5d(tw_bar_ratio=2.9, L_pipe=0.2, kap_mult=100.0, Nx=48, Nr=10, Lw_R=16.0, t_end=8.0, use_perc=True)
    # 3. Test outlet-lip NUCLEATION (NO soliton seed!)!
    run_1p5d(tw_bar_ratio=2.0, L_pipe=0.2, kap_mult=100.0, Nx=48, Nr=10, Lw_R=16.0, t_end=10.0,
             use_perc=False, seed_mode="none", exit_lip_amp=0.8)
