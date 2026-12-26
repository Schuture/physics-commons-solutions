"""Reproducible Navier wall-slip study for PC-007924 (b/R = 0.0 .. 0.30, PERC and noPerc)."""
import csv, os, sys
import numpy as np
from scipy.sparse import csc_matrix, bmat, diags
from scipy.sparse.linalg import spsolve

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import sim_soliton as m

def run_slip_case(slip_b_R, use_perc, ms1=0.42, tw_bar=2.0, kap_mult=100.0,
                  Nx=48, Nr=10, Lw_R=16.0, t_end=8.0, gf=0.5, L_pipe=0.2, phi_b=0.405):
    tc, _, ts_wc, gs_wc = m.compute_wc_curve(phi_b, ms1=ms1)
    eta0_loc = m.eta_S * (m.phi0 - phi_b)**(-2)
    R = 5.15e-3
    Qc_loc = np.pi * R**3 * tc / (4 * eta0_loc)
    Uc_loc = Qc_loc / (np.pi * R**2)
    L_nd = L_pipe / R
    C_D = (m.kappa0 * kap_mult * tc) / (m.eta_l * R * Uc_loc)
    J_sc = m.eta_l * (Uc_loc / R) / tc
    Ps_nd = m.P_star / tc
    vv = np.isfinite(gs_wc) & (ts_wc <= 0.85 * tc)
    t_ref = ts_wc[vv][-1]
    q_ref = np.pi * R**3 / t_ref**3 * np.trapezoid(ts_wc[vv]**2 * gs_wc[vv], ts_wc[vv]) / Qc_loc
    c_lam = (t_ref / tc) / q_ref
    dx = Lw_R / Nx; dr = 1.0 / Nr
    x = np.linspace(-Lw_R + 0.5*dx, -0.5*dx, Nx)
    r = np.linspace(0.5*dr, 1.0 - 0.5*dr, Nr)
    rf = np.linspace(0.0, 1.0, Nr + 1)
    W_r = (rf[1:]**3 - rf[:-1]**3) / 3.0
    W_r[-1] += slip_b_R
    Npsi = Nx * Nr
    rows, cols, vals = [], [], []
    vol = np.zeros(Npsi)
    for i in range(Nx):
        for j in range(Nr):
            idx = i * Nr + j; vol[idx] = (rf[j+1]**2 - rf[j]**2) * dx; diag = 0.0
            for ii in (i-1, i+1):
                c = (rf[j+1]**2 - rf[j]**2) / dx
                if 0 <= ii < Nx: rows.append(idx); cols.append(ii*Nr+j); vals.append(-c); diag += c
                else: diag += 2.0 * c
            for jj, rff in ((j-1, rf[j]), (j+1, rf[j+1])):
                if 0 <= jj < Nr: c = 2.0*rff*dx/dr; rows.append(idx); cols.append(i*Nr+jj); vals.append(-c); diag += c
            rows.append(idx); cols.append(idx); vals.append(diag)
    M_lap = csc_matrix((vals, (rows, cols)), shape=(Npsi, Npsi))
    pt_r, pt_c, pt_v, tw_r, tw_c, tw_v = [], [], [], [], [], []
    for i in range(Nx - 1):
        pt_r += [i, i]; pt_c += [i, i+1]; pt_v += [1.0, -1.0]; tw_r += [i, i]; tw_c += [i, i+1]; tw_v += [-dx, -dx]
    pt_r.append(Nx-1); pt_c.append(Nx-1); pt_v.append(1.0); tw_r.append(Nx-1); tw_c.append(Nx-1); tw_v.append(-dx)
    M_pt = csc_matrix((pt_v, (pt_r, pt_c)), shape=(Nx, Nx))
    M_pt_tw = csc_matrix((tw_v, (tw_r, tw_c)), shape=(Nx, Nx))
    idx_psi = np.arange(Npsi); idx_x = np.repeat(np.arange(Nx), Nr)
    x_frac = (-x / Lw_R); x_frac_full = np.repeat(x_frac, Nr)
    Z_pn = csc_matrix((Npsi, 1)); Z_tx = csc_matrix((Nx, Nx)); Z_t1 = csc_matrix((Nx, 1))
    Z_xpsi = csc_matrix((Nx, Npsi)); Z_x1 = csc_matrix((Nx, 1))
    I_dpw = csc_matrix(np.array([[1.0]]))
    J_u_dpw = csc_matrix(np.array([[0.5]])); J_u_u = csc_matrix(np.array([[(L_nd - Lw_R) * c_lam]]))
    Z_1p = csc_matrix((1, Npsi)); Z_1x = csc_matrix((1, Nx)); Z_11 = csc_matrix((1, 1))
    g0 = 0.5; eps_mu = 1e-2

    def solve_mono(psi0, tw0, pt0, dpw0, u0, phi_v, f_v, C_D_loc=C_D, max_it=50, tol_p=1e-5, tol_t=1e-4):
        pp_s = C_D_loc * psi0.copy(); sw = np.log(np.maximum(tw0.copy(), 1e-3))
        pt = pt0.copy(); dpw = float(dpw0); u_v = float(u0)
        def ev(pps, swv, ptv, dpwv, uv):
            tv = np.exp(np.clip(swv, -6.0, 12.0)); psi_v = pps / C_D_loc
            P_lam = c_lam * uv / m.mu_ref
            P_perc = (ptv - dpwv * x_frac) if use_perc else np.zeros(Nx)
            Pp_raw = P_lam + P_perc[:, None] + psi_v
            Pp = m.softplus(Pp_raw - 0.05, 0.05) + 0.05; dPp = m.dsoftplus(Pp_raw - 0.05, 0.05)
            mu_t = (tv[:, None] * r[None, :]) / Pp
            J_2d = m.invert_J_quad(mu_t, f_v, eps_mu, ms1=ms1)
            gdot = J_2d * Pp / J_sc
            phiJ = m.phi0 - (m.phi0 - m.phi1) * f_v
            phi_st = m.phi_st_bgp(phiJ, J_2d)
            S_sc_v = (1.0 / (phi_v * g0)) * gdot * (phi_v - phi_st)
            return (M_lap @ pps.ravel() - vol * S_sc_v.ravel(), (gdot @ W_r) - uv, M_pt @ ptv + M_pt_tw @ tv,
                    np.array([dpwv - 2.0 * dx * np.sum(tv)]),
                    np.array([0.5 * dpwv + (L_nd - Lw_R) * c_lam * uv - L_nd * tw_bar])), \
                   dict(Pp=Pp, dPp=dPp, mu_t=mu_t, J=J_2d, gdot=gdot, phi_st=phi_st, S_sc=S_sc_v, tv=tv, psi=psi_v)
        lam_lm = 0.0
        for it in range(max_it):
            (Rp, Rt, Rpt, Rdp, Ru), d = ev(pp_s, sw, pt, dpw, u_v)
            sc_p = max(np.max(np.abs(vol * d["S_sc"].ravel())), np.max(np.abs(M_lap @ pp_s.ravel())), 1e-4)
            sc_t = max(abs(u_v), 0.05); sc_pt = max(dpw, 1.0); sc_u = L_nd * tw_bar
            e_p = np.max(np.abs(Rp)) / sc_p; e_t = np.max(np.abs(Rt)) / sc_t
            e_u = abs(Ru[0]) / sc_u; e_pt = np.max(np.abs(Rpt)) / sc_pt
            if e_p < tol_p and e_t < tol_t and e_u < 1e-6 and e_pt < 1e-6: break
            tv = d["tv"]; Pp = d["Pp"]; J_2d = d["J"]
            dJdmu = m.dJ_dmu_quad(d["mu_t"], f_v, J_2d, eps_mu, ms1=ms1)
            dg_dtau = dJdmu / J_sc; dg_dPp = (J_2d - dJdmu * d["mu_t"]) / J_sc
            dJ_dtau = dJdmu / Pp; dJ_dPp = -dJdmu * d["mu_t"] / Pp
            inv_c = 1.0 / (phi_v * g0); phiJ = m.phi0 - (m.phi0 - m.phi1) * f_v
            dph_ = phi_v - d["phi_st"]; dphist_dJ = m.dphi_st_dJ_bgp(phiJ, J_2d)
            dS_dtau = inv_c * (dg_dtau * dph_ - d["gdot"] * dphist_dJ * dJ_dtau)
            dS_dPp  = inv_c * (dg_dPp  * dph_ - d["gdot"] * dphist_dJ * dJ_dPp)
            dS_dPr = (dS_dPp * d["dPp"]).ravel(); dg_dPr = dg_dPp * d["dPp"]
            inv_cd = 1.0 / C_D_loc; rm = r[None, :]
            lm_p = lam_lm * np.maximum(np.abs(vol * dS_dPr * inv_cd) + M_lap.diagonal(), 1.0)
            J11 = M_lap + diags(-vol * dS_dPr * inv_cd + lm_p, format='csc')
            J12 = csc_matrix((-vol * (dS_dtau * rm * tv[:, None]).ravel(), (idx_psi, idx_x)), shape=(Npsi, Nx))
            J13 = csc_matrix((-vol * dS_dPr, (idx_psi, idx_x)), shape=(Npsi, Nx)) if use_perc else csc_matrix((Npsi, Nx))
            J14 = csc_matrix((vol * dS_dPr * x_frac_full)[:, None]) if use_perc else Z_pn
            J15 = csc_matrix((-vol * dS_dPr * (c_lam / m.mu_ref))[:, None])
            J21 = csc_matrix(((dg_dPr * inv_cd * W_r[None, :]).ravel(), (idx_x, idx_psi)), shape=(Nx, Npsi))
            diag_sw = ((dg_dtau * rm) @ W_r) * tv
            J22 = diags(diag_sw + lam_lm * np.maximum(np.abs(diag_sw), 0.1), format='csc')
            J23 = diags(dg_dPr @ W_r, format='csc') if use_perc else Z_tx
            J24 = csc_matrix((-(dg_dPr @ W_r) * x_frac)[:, None]) if use_perc else Z_t1
            J25 = csc_matrix(((dg_dPr @ W_r) * (c_lam / m.mu_ref) - 1.0)[:, None])
            J32 = M_pt_tw @ diags(tv, format='csc'); J42 = csc_matrix((-2.0 * dx * tv)[None, :])
            Jmat = bmat([[J11,J12,J13,J14,J15],[J21,J22,J23,J24,J25],[Z_xpsi,J32,M_pt,Z_x1,Z_x1],[Z_1p,J42,Z_1x,I_dpw,Z_11],[Z_1p,Z_1x,Z_1x,J_u_dpw,J_u_u]], format='csc')
            step = spsolve(Jmat, -np.concatenate([Rp, Rt, Rpt, Rdp, Ru]))
            dpps = step[:Npsi].reshape(Nx, Nr); dsw = step[Npsi:Npsi+Nx]; dpts = step[Npsi+Nx:Npsi+2*Nx]; ddpw = step[-2]; dus = step[-1]
            msw = np.max(np.abs(dsw)); alpha = min(1.0, 2.0 / msw) if msw > 2.0 else 1.0
            if dus < 0 and u_v + alpha * dus < 1e-4: alpha = min(alpha, max(0.9*(u_v-1e-4)/(-dus), 1e-3))
            def merit(p_t, s_t, pt_t, dpw_t, u_t):
                (rp, rt, rpt, rdp, ru), _ = ev(p_t, s_t, pt_t, dpw_t, u_t)
                return np.sum((rp/sc_p)**2)+np.sum((rt/sc_t)**2)+np.sum((rpt/sc_pt)**2)+(rdp[0]/sc_pt)**2+(ru[0]/sc_u)**2
            m0 = merit(pp_s, sw, pt, dpw, u_v); ok = False
            for _ in range(12):
                p_t = pp_s + alpha*dpps; s_t = np.clip(sw + alpha*dsw, -5.0, 11.0)
                pt_t = pt + alpha*dpts; dpw_t = max(dpw + alpha*ddpw, 0.05); u_t = max(u_v + alpha*dus, 1e-4)
                mt = merit(p_t, s_t, pt_t, dpw_t, u_t)
                if np.isfinite(mt) and mt < m0:
                    pp_s, sw, pt, dpw, u_v = p_t, s_t, pt_t, dpw_t, u_t
                    lam_lm = max(lam_lm * 0.2, 0.0) if lam_lm > 1e-6 else 0.0; ok = True; break
                alpha *= 0.5
            if not ok: lam_lm = 1e-4 if lam_lm == 0.0 else min(lam_lm * 10.0, 1e5)
        (_, _, _, _, _), d = ev(pp_s, sw, pt, dpw, u_v)
        gdot = d["gdot"]; tv = d["tv"]; psi_v = d["psi"]
        u_slip = slip_b_R * gdot[:, -1]
        ux = u_slip[:, None] + np.cumsum((gdot[:, ::-1] * dr), axis=1)[:, ::-1] - 0.5 * gdot * dr
        ux_ext = np.vstack([ux[0:1, :], ux, ux[-1:, :]])
        dux_dx = (ux_ext[2:, :] - ux_ext[:-2, :]) / (2.0 * dx)
        rur_f = np.zeros((Nx, Nr + 1))
        for j in range(Nr): rur_f[:, j+1] = rur_f[:, j] - dux_dx[:, j] * r[j] * dr
        ur_c = 0.5 * (rur_f[:, :-1] / np.maximum(rf[:-1][None, :], 0.5*dr) + rur_f[:, 1:] / rf[1:][None, :])
        ur_c[:, 0] = 0.5 * rur_f[:, 1] / rf[1]
        pf = dpw * x_frac[:, None] - psi_v
        pf_x = np.zeros_like(pf); pf_x[1:-1,:] = (pf[2:,:]-pf[:-2,:])/(2*dx); pf_x[0,:] = (pf[1,:]-dpw)/(1.5*dx); pf_x[-1,:] = -pf[-2,:]/(1.5*dx)
        pf_r = np.zeros_like(pf); pf_r[:,1:-1] = (pf[:,2:]-pf[:,:-2])/(2*dr); pf_r[:,0] = (pf[:,1]-pf[:,0])/dr; pf_r[:,-1] = (pf[:,-1]-pf[:,-2])/dr
        d.update(ux=ux, ur=ur_c, up_x=ux+C_D_loc*pf_x, up_r=ur_c+C_D_loc*pf_r, it=it+1, e_p=e_p, e_t=e_t, e_u=e_u)
        return psi_v, tv, pt, dpw, u_v, d

    phi = np.full((Nx, Nr), phi_b)
    f_st = 0.9 * np.exp(-((x[:, None] + 1.5) / 0.6)**2) * np.ones((1, Nr))
    tw = np.full(Nx, 0.8); pt = (np.cumsum((tw*dx)[::-1])[::-1]-0.5*tw*dx)*2.0; dpw = 2.0*np.sum(tw)*dx
    psi = np.zeros((Nx, Nr)); u_v = 0.6
    for mult in [1e3, 1e2, 20.0, 5.0, 2.0, 1.0]:
        psi, tw, pt, dpw, u_v, d = solve_mono(psi, tw, pt, dpw, u_v, phi, f_st, C_D_loc=C_D*mult, tol_p=1e-6, tol_t=1e-5)
    t = 0.0; dt = 0.02; hist = []
    while t <= t_end + 1e-9:
        ix = np.argmax(tw); w50 = np.sum(tw > max(2.0, 0.5*tw[ix]))*dx; w10 = np.sum(tw > max(2.0, 0.1*tw[ix]))*dx
        tw_ex = np.maximum(tw - max(2.0, 0.1*tw[ix]), 0.0)
        xc = float(np.sum(x*tw_ex)/np.sum(tw_ex)) if np.sum(tw_ex)>0 else float(x[ix])
        u_avg = float(np.sum(d["ux"][ix,:]*2.0*r*dr))
        u_y50 = (slip_b_R + 0.01) * d["gdot"][ix, -1] / max(u_avg, 1e-5)
        u_y50_up = (slip_b_R + 0.01) * d["gdot"][0, -1] / max(u_avg, 1e-5)
        hist.append((t, xc, u_v, float(tw[ix]), float(w50), float(w10), float(d["gdot"][ix,-1]), float(u_y50), float(u_y50_up)))
        if tw[ix] > 5.0 and xc < -Lw_R + 2.5 and t > 0.5: break
        up_x, up_r, gdot, phi_st = d["up_x"], d["up_r"], d["gdot"], d["phi_st"]
        dt = min(dt, 0.04, 0.35 / max(np.max(np.abs(up_x))/dx + np.max(np.abs(up_r))/dr, 1e-3))
        phi_xL = np.vstack([np.full((1, Nr), phi_b), phi[:-1, :]]); phi_xR = np.vstack([phi[1:, :], phi[-1:, :]])
        dphi_dx = np.where(up_x >= 0, (phi - phi_xL)/dx, (phi_xR - phi)/dx)
        phi_rL = np.hstack([phi[:, 0:1], phi[:, :-1]]); phi_rR = np.hstack([phi[:, 1:], phi[:, -1:]])
        dphi_dr = np.where(up_r >= 0, (phi - phi_rL)/dr, (phi_rR - phi)/dr)
        f_eq = np.exp(-Ps_nd / np.maximum(d["Pp"], 1e-4))
        f_xL = np.vstack([np.zeros((1, Nr)), f_st[:-1, :]]); f_xR = np.vstack([f_st[1:, :], f_st[-1:, :]])
        df_dx = np.where(up_x >= 0, (f_st - f_xL)/dx, (f_xR - f_st)/dx)
        f_rL = np.hstack([f_st[:, 0:1], f_st[:, :-1]]); f_rR = np.hstack([f_st[:, 1:], f_st[:, -1:]])
        df_dr = np.where(up_r >= 0, (f_st - f_rL)/dr, (f_rR - f_st)/dr)
        ok = False
        for _ in range(10):
            if dt < 1e-5: break
            lp = dt*gdot/g0; phi_n = np.clip((phi - dt*(up_x*dphi_dx+up_r*dphi_dr)+lp*phi_st)/(1+lp), 0.25, m.phi0-1e-4)
            lf = dt*gdot/gf; f_n = np.clip((f_st - dt*(up_x*df_dx+up_r*df_dr)+lf*f_eq)/(1+lf), 0.0, 1.0)
            psi_n, tw_n, pt_n, dpw_n, u_n, d_n = solve_mono(psi, tw, pt, dpw, u_v, phi_n, f_n)
            if d_n["e_p"] < 2e-4 and d_n["e_t"] < 2e-3 and d_n["e_u"] < 1e-5:
                psi, tw, pt, dpw, u_v, d = psi_n, tw_n, pt_n, dpw_n, u_n, d_n; phi, f_st = phi_n, f_n; t += dt
                if d["it"] <= 8: dt = min(dt*1.3, 0.04)
                ok = True; break
            dt *= 0.5
        if not ok: break
    h = np.array(hist)
    mk = (h[:,0] >= 2.0) & (h[:,1] > -Lw_R + 4.0)
    if mk.sum() < 3: mk = np.ones(len(h), dtype=bool)
    c = float(-np.polyfit(h[mk,0], h[mk,1], 1)[0]); um = float(h[mk,2].mean())
    return dict(perc=int(use_perc), b_over_R=slip_b_R, u=round(um, 3), c=round(c, 3),
                c_over_u=round(c/um, 2), tw_max=round(float(h[mk,3].mean()), 1),
                w50=round(float(h[mk,4].mean()), 2), w10=round(float(h[mk,5].mean()), 2),
                gdw=round(float(h[mk,6].mean()), 2), Uw50_FS=round(float(h[mk,7].mean()), 3),
                Uw50_up=round(float(h[mk,8].mean()), 3))

def main():
    rows = [run_slip_case(b, True) for b in [0.0, 0.01, 0.03, 0.10, 0.30]] + \
           [run_slip_case(b, False) for b in [0.0, 0.03, 0.10, 0.30]]
    out = os.path.join(HERE, "slip_table.csv")
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)
    for r in rows:
        print(r)
    print(f"Wrote {out}")

if __name__ == "__main__":
    main()
