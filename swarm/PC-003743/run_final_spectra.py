"""Final real-time spacelike & timelike spectral analysis, low-(omega, |p|) critical
ridge characterization, 2f crossover-ridge audit, moat-CEP endpoint-approach double-peak
study, renormalization robustness, positivity audit, and convergence driver for PC-003743.

Reads freshly computed static_results.json and static_final.json from the same directory,
uses the verified baryon-number vertex v_mu = [2 h_l B_S0, h_s B_S0, -i h_w chi_0, -i g_s chi_3, -i g_s chi_8],
and saves final_spectra.json + final_grids.npz.
"""
import os, sys, json, time, warnings
warnings.filterwarnings('ignore')
HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import numpy as np
import pqmv_lib as pl
import polarization as pol
import spectral_analysis as sp
import run_spectral as rs
import check_ry_moat_cep as crm

pl.K_GRID, pl.MEAS = pl.make_k_quad(300.0, 256)

def fast_map_21f(mod, T, muB, y, ps, ws, gs=1.954, vac_scheme='vs_msbar_o4',
                 M_ren=650.0, w0_kinetic=False, eps=0.0, n_panel=24, lc_margin=0.5):
    H0, a3, a8i, ih = mod.static_hessian_5x5(T, muB, y, gs=gs)
    H0 = 0.5 * (H0 + H0.T)
    ev0, r0, l0, u0 = sp._soft_biorth_vec(H0)
    evH, VH = np.linalg.eig(H0)
    i_sl = int(np.argmax(np.abs(VH[0, :])))

    hsl, hss, phi, phib, wi = y
    mu_eff = muB / 3.0 - mod.h_w * wi
    hl = 0.5 * mod.gm; hs = mod.gm / np.sqrt(2.0); hw = mod.h_w
    ml = hl * hsl; ms = hs * hss
    mpi2_tree, _ = mod.tree_masses_pi_K(hsl, hss)

    bl0 = pol.bubbles_full_color_avg(0.0, 0.0, ml, mod.ml0, T, mu_eff, a3, a8i, scheme='none', n_panel=48)
    bs0 = pol.bubbles_full_color_avg(0.0, 0.0, ms, mod.ms0, T, mu_eff, a3, a8i, scheme='none', n_panel=48)
    def asm(bl_, bs_):
        M = np.zeros((5, 5), dtype=np.complex128)
        M[0, 0] = 2.0 * hl * hl * bl_['SS_1']
        M[1, 1] = hs * hs * bs_['SS_1']
        M[0, 2] = M[2, 0] = 1j * 2.0 * hl * hw * bl_['S0_1']
        M[1, 2] = M[2, 1] = 1j * hs * hw * bs_['S0_1']
        M[0, 3] = M[3, 0] = 1j * gs * 2.0 * hl * bl_['S0_3']
        M[0, 4] = M[4, 0] = 1j * gs * 2.0 * hl * bl_['S0_8']
        M[1, 3] = M[3, 1] = 1j * gs * hs * bs_['S0_3']
        M[1, 4] = M[4, 1] = 1j * gs * hs * bs_['S0_8']
        M[2, 2] = hw * hw * (2.0 * bl_['00_1'] + bs_['00_1'])
        M[2, 3] = M[3, 2] = gs * hw * (2.0 * bl_['00_3'] + bs_['00_3'])
        M[2, 4] = M[4, 2] = gs * hw * (2.0 * bl_['00_8'] + bs_['00_8'])
        M[3, 3] = gs * gs * (2.0 * bl_['00_33'] + bs_['00_33'])
        M[3, 4] = M[4, 3] = gs * gs * (2.0 * bl_['00_38'] + bs_['00_38'])
        M[4, 4] = gs * gs * (2.0 * bl_['00_88'] + bs_['00_88'])
        return M
    M0 = asm(bl0, bs0)
    D = sp.D_E2M

    keys = ['biorth_crit0', 'biorth_critp', 'herm_crit0', 'sigma_l', 'unmix_sl',
            'density_3x3', 'poly_4x4', 'nB_nB', 'unmix_pi', 'min_neg_im', 'min_neg_im_mat3']
    nw, np_ = len(ws), len(ps)
    grid = {k: np.full((nw, np_), np.nan) for k in keys}
    for ip, p in enumerate(ps):
        bl_s = pol.bubbles_full_color_avg(0.0, p, ml, mod.ml0, T, mu_eff, a3, a8i,
                                          scheme=vac_scheme, M_ren=M_ren, eps=0.0, n_panel=n_panel)
        bs_s = pol.bubbles_full_color_avg(0.0, p, ms, mod.ms0, T, mu_eff, a3, a8i,
                                          scheme=vac_scheme, M_ren=M_ren, eps=0.0, n_panel=n_panel)
        Kp = np.diag([p*p, p*p, p*p if w0_kinetic else 0.0, p*p, p*p]).astype(np.complex128)
        G2_st = 0.5 * ((H0 + Kp + asm(bl_s, bs_s) - M0) + (H0 + Kp + asm(bl_s, bs_s) - M0).T)
        _, rp, lp, _ = sp._soft_biorth_vec(G2_st)
        for iw, w in enumerate(ws):
            if w <= 0.0 or w >= p - min(lc_margin, 0.05 * p): continue
            z = w + 1j * eps; q2_E = p*p - z*z
            bl = pol.bubbles_full_color_avg(w, p, ml, mod.ml0, T, mu_eff, a3, a8i,
                                            scheme=vac_scheme, M_ren=M_ren, eps=eps, n_panel=n_panel)
            bs = pol.bubbles_full_color_avg(w, p, ms, mod.ms0, T, mu_eff, a3, a8i,
                                            scheme=vac_scheme, M_ren=M_ren, eps=eps, n_panel=n_panel)
            Kt = np.diag([q2_E, q2_E, p*p if w0_kinetic else 0.0, p*p, p*p]).astype(np.complex128)
            G2 = 0.5 * ((H0 + Kt + asm(bl, bs) - M0) + (H0 + Kt + asm(bl, bs) - M0).T)
            G_E = np.linalg.inv(G2)
            G2_M = D @ G2 @ D
            G_M = np.linalg.inv(G2_M)
            nim = -np.imag(D @ (G2 - H0) @ D)
            min_nim = float(np.min(np.linalg.eigvalsh(nim)))
            min_nim_m3 = float(np.min(np.linalg.eigvalsh(nim[:3, :3])))
            g3 = np.linalg.inv(G2[np.ix_([0,1,2],[0,1,2])])[0, 0]
            g4 = np.linalg.inv(G2[np.ix_([0,1,3,4],[0,1,3,4])])[0, 0]
            gpi = 1.0 / (mpi2_tree + q2_E + 2.0 * hl * hl * bl['PP_1'])
            chi0 = 2.0 * bl['00_1'] + bs['00_1']
            v_mu = np.array([2.0*hl*bl['S0_1'], hs*bs['S0_1'], -1j*hw*chi0,
                             -1j*gs*(2.0*bl['00_3']+bs['00_3']), -1j*gs*(2.0*bl['00_8']+bs['00_8'])],
                            dtype=np.complex128)
            gnb = (1.0 / 9.0) * (chi0 + v_mu @ (G_E @ v_mu))
            ip_pi = 1.0 / np.pi
            grid['biorth_crit0'][iw, ip] = float(ip_pi * np.imag(l0 @ (G_E @ r0)))
            grid['biorth_critp'][iw, ip] = float(ip_pi * np.imag(lp @ (G_E @ rp)))
            grid['herm_crit0'][iw, ip]   = float(ip_pi * np.imag(np.vdot(u0, G_M @ u0)))
            grid['sigma_l'][iw, ip]      = float(ip_pi * np.imag(G_E[0, 0]))
            grid['unmix_sl'][iw, ip]     = float(ip_pi * np.imag(1.0 / G2[0, 0]))
            grid['density_3x3'][iw, ip]  = float(ip_pi * np.imag(g3))
            grid['poly_4x4'][iw, ip]     = float(ip_pi * np.imag(g4))
            grid['nB_nB'][iw, ip]        = float(ip_pi * np.imag(gnb))
            grid['unmix_pi'][iw, ip]     = float(ip_pi * np.imag(gpi))
            grid['min_neg_im'][iw, ip]   = min_nim
            grid['min_neg_im_mat3'][iw, ip] = min_nim_m3
    meta = dict(ev0_re=float(np.real(ev0)), ev0_im=float(np.imag(ev0)),
                ev_sig=float(np.real(evH[i_sl])),
                r0_abs_norm=(np.abs(r0)/np.sum(np.abs(r0))).tolist(),
                u0_sq_norm=(np.abs(u0)**2).tolist(), H0_sl_sl=float(np.real(H0[0, 0])),
                ml=float(ml), ms=float(ms), in_haar=bool(ih), a3=float(a3), a8i=float(a8i),
                min_neg_im_mat3=float(np.nanmin(grid['min_neg_im_mat3'])))
    return grid, meta

def fast_map_2f(m2f, T, muB, y, ps, ws, gs=1.954, vac_scheme='vs_msbar_o4',
                M_ren=650.0, w0_kinetic=False, eps=0.0, n_panel=24, lc_margin=0.5):
    n = 4 if m2f.use_poly else 2
    D = np.diag([1.0, 1j, 1j, 1j][:n])
    _, H0 = m2f.gamma2_4x4(0.0, 0.0, T, muB, y, gs=gs, vac_scheme=vac_scheme,
                           M_ren=M_ren, w0_kinetic=w0_kinetic, eps=0.0, n_panel=48)
    H0 = 0.5 * (H0 + H0.T)
    ev0, V0 = np.linalg.eig(H0)
    i0 = int(np.argmax(np.abs(V0[0, :])))
    r0 = V0[:, i0].copy(); cn = np.dot(r0, r0)
    r0 = r0 / np.sqrt(cn) if abs(cn) > 1e-10 else r0
    l0 = r0
    u0 = np.linalg.inv(D) @ r0; u0 = u0 / max(np.linalg.norm(u0), 1e-12)
    s, phi, phib, wi = y
    mu_eff = muB / 3.0 - m2f.h_w * wi; hs = 0.5 * m2f.h; mq = hs * s
    a3, a8i = pl.invert_poly_to_a(phi, phib, T) if m2f.use_poly else (0.0, 0.0)
    bl0 = pol.bubbles_full_color_avg(0.0, 0.0, mq, m2f.mq0, T, mu_eff, a3, a8i, scheme='none', n_panel=48)
    def asm(b):
        M = np.zeros((n, n), dtype=np.complex128)
        M[0, 0] = 2.0 * hs * hs * b['SS_1']
        M[0, 1] = M[1, 0] = 1j * 2.0 * hs * m2f.h_w * b['S0_1']
        M[1, 1] = m2f.h_w**2 * 2.0 * b['00_1']
        if n == 4:
            M[0, 2] = M[2, 0] = 1j * gs * 2.0 * hs * b['S0_3']
            M[0, 3] = M[3, 0] = 1j * gs * 2.0 * hs * b['S0_8']
            M[1, 2] = M[2, 1] = gs * m2f.h_w * 2.0 * b['00_3']
            M[1, 3] = M[3, 1] = gs * m2f.h_w * 2.0 * b['00_8']
            M[2, 2] = gs * gs * 2.0 * b['00_33']
            M[2, 3] = M[3, 2] = gs * gs * 2.0 * b['00_38']
            M[3, 3] = gs * gs * 2.0 * b['00_88']
        return M
    M0 = asm(bl0)
    keys = ['biorth_crit0', 'biorth_critp', 'herm_crit0', 'sigma_l', 'unmix_sl', 'nB_nB', 'min_neg_im']
    nw, np_ = len(ws), len(ps)
    grid = {k: np.full((nw, np_), np.nan) for k in keys}
    for ip, p in enumerate(ps):
        bls = pol.bubbles_full_color_avg(0.0, p, mq, m2f.mq0, T, mu_eff, a3, a8i,
                                         scheme=vac_scheme, M_ren=M_ren, eps=0.0, n_panel=n_panel)
        Kp = np.diag([p*p, p*p if w0_kinetic else 0.0] + ([p*p, p*p] if n==4 else [])).astype(np.complex128)
        G2_st = 0.5 * ((H0 + Kp + asm(bls) - M0) + (H0 + Kp + asm(bls) - M0).T)
        evp, Vp = np.linalg.eig(G2_st)
        ip_ = int(np.argmax([abs(np.vdot(r0, Vp[:, k])) for k in range(n)]))
        rp = Vp[:, ip_].copy(); cnp = np.dot(rp, rp)
        rp = rp / np.sqrt(cnp) if abs(cnp) > 1e-10 else rp; lp = rp
        for iw, w in enumerate(ws):
            if w <= 0.0 or w >= p - min(lc_margin, 0.05 * p): continue
            z = w + 1j * eps; q2_E = p*p - z*z
            bl = pol.bubbles_full_color_avg(w, p, mq, m2f.mq0, T, mu_eff, a3, a8i,
                                            scheme=vac_scheme, M_ren=M_ren, eps=eps, n_panel=n_panel)
            Kt = np.diag([q2_E, p*p if w0_kinetic else 0.0] + ([p*p, p*p] if n==4 else [])).astype(np.complex128)
            G2 = 0.5 * ((H0 + Kt + asm(bl) - M0) + (H0 + Kt + asm(bl) - M0).T)
            G_E = np.linalg.inv(G2)
            G2_M = D @ G2 @ D
            G_M = np.linalg.inv(G2_M)
            min_nim = float(np.min(np.linalg.eigvalsh(-np.imag(D @ (G2 - H0) @ D))))
            chi0 = 2.0 * bl['00_1']
            v_mu = np.array([2.0*hs*bl['S0_1'], -1j*m2f.h_w*chi0] +
                            ([-1j*gs*2.0*bl['00_3'], -1j*gs*2.0*bl['00_8']] if n==4 else []),
                            dtype=np.complex128)
            gnb = (1.0 / 9.0) * (chi0 + v_mu @ (G_E @ v_mu))
            ip_pi = 1.0 / np.pi
            grid['biorth_crit0'][iw, ip] = float(ip_pi * np.imag(l0 @ (G_E @ r0)))
            grid['biorth_critp'][iw, ip] = float(ip_pi * np.imag(lp @ (G_E @ rp)))
            grid['herm_crit0'][iw, ip]   = float(ip_pi * np.imag(np.vdot(u0, G_M @ u0)))
            grid['sigma_l'][iw, ip]      = float(ip_pi * np.imag(G_E[0, 0]))
            grid['unmix_sl'][iw, ip]     = float(ip_pi * np.imag(1.0 / G2[0, 0]))
            grid['nB_nB'][iw, ip]        = float(ip_pi * np.imag(gnb))
            grid['min_neg_im'][iw, ip]   = min_nim
    meta = dict(ev_sig=float(np.real(ev0[i0])), ev_soft=float(np.min(np.real(ev0))),
                H0_sl=float(np.real(H0[0, 0])), ml=float(mq),
                r0_abs_norm=(np.abs(r0)/np.sum(np.abs(r0))).tolist(),
                u0_sq_norm=(np.abs(u0)**2).tolist())
    return grid, meta

def analyze_slice_1d(x, y):
    pks = sp.find_peaks_1d(x, y)
    if len(pks) < 2:
        return dict(n_peaks=len(pks), top_peaks=[dict(pos=p[0], h=p[1]) for p in pks])
    t2 = sorted(pks[:2], key=lambda t: t[0])
    i1, i2 = sorted([t2[0][2], t2[1][2]])
    valley = float(np.nanmin(y[i1:i2+1]))
    val_x = float(x[i1 + int(np.nanargmin(y[i1:i2+1]))])
    hmin = min(t2[0][1], t2[1][1])
    rel_dip = (hmin - valley) / max(hmin, 1e-30)
    return dict(
        n_peaks=len(pks),
        p1=dict(pos=t2[0][0], h=t2[0][1]),
        p2=dict(pos=t2[1][0], h=t2[1][1]),
        valley=dict(pos=val_x, h=valley),
        rel_dip=float(rel_dip),
    )

def fixed_p_ridge_profile(mod, T, muB, y, p_list, gs=1.954, vac_scheme='vs_msbar_o4', n_panel=32):
    """For each fixed |p| in p_list, find exact max over omega in (0, p) via fine ratio scan
    plus local quadratic refinement, for biorth_crit0, herm_crit0, sigma_l, unmix_sl."""
    H0, _, _, _ = mod.static_hessian_5x5(T, muB, y, gs=gs)
    ev0, r0, l0, u0 = sp._soft_biorth_vec(H0)
    rats = np.concatenate([np.linspace(0.005, 0.25, 40), np.linspace(0.26, 0.85, 25)])
    rows = []
    for p in p_list:
        ws = p * rats
        vals = {ch: np.empty(len(ws)) for ch in ['biorth_crit0', 'herm_crit0', 'sigma_l', 'unmix_sl']}
        for iw, w in enumerate(ws):
            d = sp.compute_spectral_point(mod, w, p, T, muB, y, H0, r0, l0, u0,
                                          gs=gs, vac_scheme=vac_scheme, n_panel=n_panel)
            for ch in vals: vals[ch][iw] = d[ch]
        rec = dict(p=float(p))
        for ch, arr in vals.items():
            pks = sp.find_peaks_1d(ws, arr)
            if pks:
                w_pk, h_pk = pks[0][0], pks[0][1]
            else:
                im = int(np.argmax(arr)); w_pk, h_pk = float(ws[im]), float(arr[im])
            rec[ch] = dict(omega_max=w_pk, v_phase=w_pk/p, height=h_pk)
        rec['enh_biorth'] = rec['biorth_crit0']['height'] / rec['unmix_sl']['height']
        rec['enh_herm']   = rec['herm_crit0']['height'] / rec['unmix_sl']['height']
        rec['enh_sl']     = rec['sigma_l']['height'] / rec['unmix_sl']['height']
        rows.append(rec)
    return dict(ev0_re=float(np.real(ev0)), H0_sl=float(np.real(H0[0, 0])), rows=rows)

def main():
    t0 = time.time()
    sr = json.load(open(os.path.join(HERE, 'static_results.json')))
    sf = json.load(open(os.path.join(HERE, 'static_final.json')))
    out = {'regime_A': {}, 'low_wp_ridge_21f': {}, 'softening_21f': {},
           'regime_B': {}, 'crossover_ridge_2f': {}, 'stable_moat_cep_665_2f': {},
           'moat_cep_approach_2f': {}, 'moat_cep_hw0_2f': {}, 'zoom_mc_2f': {},
           'double_peak_renorm': {}, 'grid_conv_mc_2f': {}, 'timelike': {},
           'positivity_audit': {}, 'convergence': {}}
    npz_data = {}

    ps_grid = np.linspace(15.0, 495.0, 33)
    ws_grid = np.linspace(3.0, 357.0, 60)
    npz_data['ps_grid'] = ps_grid
    npz_data['ws_grid'] = ws_grid

    # ==========================================================================
    # REGIME A: 2+1f PQMV near CORRECTED CEPs + Low-(omega, |p|) critical ridge
    # ==========================================================================
    print("=== REGIME A: 2+1f PQMV near CORRECTED CEPs ===", flush=True)
    ch21 = ['biorth_crit0', 'biorth_critp', 'herm_crit0', 'sigma_l', 'unmix_sl',
            'density_3x3', 'poly_4x4', 'nB_nB', 'unmix_pi']
    p_ridge = [1.0, 3.0, 8.0, 15.0, 30.0, 60.0, 100.0]
    for hw_s in ['0.0', '1.0', '2.0']:
        hw = float(hw_s); c = sr['ceps'][hw_s]
        mod = pl.PQMV21(m_f500=475, h_w=hw, pot='log', T0_mode='sww')
        for dT in [0.5, 5.0]:
            T_pt = c['T_cep'] + dT; muB = c['muB_cep']
            y_pt = mod.solve_eom(T_pt, muB, init=c['y_cep'], multi_start=True)['y']
            g, meta = fast_map_21f(mod, T_pt, muB, y_pt, ps_grid, ws_grid, gs=1.954, vac_scheme='vs_msbar_o4', n_panel=24)
            tag = f"hw={hw_s}_dT={dT}"
            out['regime_A'][tag] = rs.summarize_map(f"2+1f {tag} (T={T_pt:.2f},muB={muB:.2f})", g, meta, ps_grid, ws_grid, ch21)
            for ch in ['biorth_crit0', 'herm_crit0', 'sigma_l', 'unmix_sl', 'nB_nB', 'unmix_pi']:
                npz_data[f"A_{tag}_{ch}"] = g[ch]
            if dT == 0.5:
                rp = fixed_p_ridge_profile(mod, T_pt, muB, y_pt, p_ridge, gs=1.954, vac_scheme='vs_msbar_o4', n_panel=32)
                out['low_wp_ridge_21f'][hw_s] = rp
                print(f"  [Point 2 ridge hw={hw_s} dT=0.5] p=1->30->100:",
                      [(r['p'], round(r['sigma_l']['v_phase'],3), f"{r['sigma_l']['height']:.2e}", f"{r['enh_sl']:.2f}x")
                       for r in rp['rows'] if r['p'] in (1.0, 8.0, 30.0, 100.0)], flush=True)

    # Softening check as dT -> 0^+ at corrected hw=0.0 and hw=2.0 CEPs (p=8 and p=30 MeV)
    print("\n=== Softening of 2+1f critical ridge as dT -> 0^+ ===", flush=True)
    for hw_s in ['0.0', '2.0']:
        hw = float(hw_s); c = sr['ceps'][hw_s]
        mod = pl.PQMV21(m_f500=475, h_w=hw, pot='log', T0_mode='sww')
        s_rows = []
        for dT in [5.0, 1.0, 0.5, 0.1]:
            T_pt = c['T_cep'] + dT; muB = c['muB_cep']
            y_pt = mod.solve_eom(T_pt, muB, init=c['y_cep'], multi_start=True)['y']
            rp = fixed_p_ridge_profile(mod, T_pt, muB, y_pt, [8.0, 30.0], gs=1.954, vac_scheme='vs_msbar_o4', n_panel=32)
            s_rows.append(dict(dT=dT, T=T_pt, ev0=rp['ev0_re'], H0_sl=rp['H0_sl'],
                               p8=rp['rows'][0], p30=rp['rows'][1]))
            r8 = rp['rows'][0]
            print(f"  hw={hw_s} dT={dT:3.1f}: ev0={rp['ev0_re']:7.1f} | p=8: w_max={r8['sigma_l']['omega_max']:.3f} "
                  f"(v={r8['sigma_l']['v_phase']:.4f}), h_sl={r8['sigma_l']['height']:.3e} ({r8['enh_sl']:.2f}x)", flush=True)
        out['softening_21f'][hw_s] = s_rows

    # Low-(omega, |p|) 2D zoom map for Fig 2 Col 1 (corrected hw=2.0, dT=0.5 MeV)
    c2 = sr['ceps']['2.0']; mod2 = pl.PQMV21(m_f500=475, h_w=2.0, pot='log', T0_mode='sww')
    y2 = mod2.solve_eom(c2['T_cep'] + 0.5, c2['muB_cep'], init=c2['y_cep'], multi_start=True)['y']
    ps_low = np.linspace(2.0, 100.0, 50)
    ws_low = np.linspace(0.2, 30.2, 61)
    g_low, meta_low = fast_map_21f(mod2, c2['T_cep'] + 0.5, c2['muB_cep'], y2, ps_low, ws_low,
                                   gs=1.954, vac_scheme='vs_msbar_o4', n_panel=24, lc_margin=0.1)
    npz_data['ps_low21'] = ps_low; npz_data['ws_low21'] = ws_low
    for ch in ['biorth_crit0', 'herm_crit0', 'sigma_l', 'unmix_sl']:
        npz_data[f"LOW21_hw2_{ch}"] = g_low[ch]

    # ==========================================================================
    # REGIME B: 2+1f PQMV deep moat points
    # ==========================================================================
    print("\n=== REGIME B: 2+1f PQMV deep moat points ===", flush=True)
    for tag, mf, hw, T_pt, muB in [
        ("hw=0.0_T60_mu1000", 475, 0.0, 60.0, 1000.0),
        ("hw=1.0_T60_mu1000", 475, 1.0, 60.0, 1000.0),
        ("hw=0.0_T45_mu1050", 475, 0.0, 45.0, 1050.0),
        ("mf400_hw=0.0_T50_mu1000", 400, 0.0, 50.0, 1000.0),
    ]:
        mod = pl.PQMV21(m_f500=mf, h_w=hw, pot='log', T0_mode='sww')
        y_pt = mod.solve_eom(T_pt, muB, init=[10.0, 75.0, 0.35, 0.42, 4.0*hw], multi_start=True)['y']
        g, meta = fast_map_21f(mod, T_pt, muB, y_pt, ps_grid, ws_grid, gs=1.954, vac_scheme='vs_msbar_o4', n_panel=24)
        out['regime_B'][tag] = rs.summarize_map(f"2+1f moat {tag}", g, meta, ps_grid, ws_grid, ch21)
        for ch in ['biorth_crit0', 'herm_crit0', 'sigma_l', 'unmix_sl', 'nB_nB', 'unmix_pi']:
            npz_data[f"B_{tag}_{ch}"] = g[ch]

    # ==========================================================================
    # POINT 3A: 2f QMV (m_sig=480) Crossover Landau-Damping Ridge Audit
    # ==========================================================================
    print("\n=== POINT 3A: 2f QMV (h=7.5, m_sig=480) Crossover Ridge & Approach to True CEP ===", flush=True)
    m25 = crm.PQMV2f(h=7.5, m_sig=480.0, h_w=2.5, use_poly=False, use_vac_pot=True)
    y25, _ = m25.solve_eom(18.0, 1100.0, [28.0, 22.0])
    ml25 = 0.5 * m25.h * y25[0]; me25 = 1100.0/3.0 - 2.5*y25[3]
    vF25 = float(np.sqrt(max(me25**2 - ml25**2, 0.0)) / me25)
    ridge_w_scan = []
    # Also save full w=3, 14, 27, 50, 70 slices for Fig 3b!
    ps_cx = np.concatenate([np.linspace(3.5, 45.0, 42), np.linspace(47.5, 320.0, 110)])
    npz_data['ps_cx_hw25'] = ps_cx
    ws_cx = [3.0, 14.0, 27.0, 50.0, 70.0]
    g_cx, meta_cx = fast_map_2f(m25, 18.0, 1100.0, y25, ps_cx, np.array(ws_cx),
                                vac_scheme='vs_msbar_o4', n_panel=36, lc_margin=0.1)
    for iw, w in enumerate(ws_cx):
        npz_data[f"CX25_w{int(w)}_herm"] = g_cx['herm_crit0'][iw]
        npz_data[f"CX25_w{int(w)}_sl"]   = g_cx['sigma_l'][iw]
        npz_data[f"CX25_w{int(w)}_unmix"] = g_cx['unmix_sl'][iw]
        npz_data[f"CX25_w{int(w)}_nB"]   = g_cx['nB_nB'][iw]
        # Find low-p peak specifically in p < 120 MeV
        mk_lo = ps_cx <= max(120.0, w / 0.45)
        sl_h = analyze_slice_1d(ps_cx, g_cx['herm_crit0'][iw])
        sl_s = analyze_slice_1d(ps_cx, g_cx['sigma_l'][iw])
        sl_n = analyze_slice_1d(ps_cx, g_cx['nB_nB'][iw])
        p_h = sl_h['p1']['pos'] if sl_h['n_peaks'] >= 2 else sl_h['top_peaks'][0]['pos']
        h_h = sl_h['p1']['h'] if sl_h['n_peaks'] >= 2 else sl_h['top_peaks'][0]['h']
        p_s = sl_s['p1']['pos'] if sl_s['n_peaks'] >= 2 else sl_s['top_peaks'][0]['pos']
        h_s = sl_s['p1']['h'] if sl_s['n_peaks'] >= 2 else sl_s['top_peaks'][0]['h']
        p_n = sl_n['top_peaks'][0]['pos'] if sl_n['top_peaks'] else 0.0
        ridge_w_scan.append(dict(omega=w, herm_p1=p_h, herm_v1=w/p_h, herm_h1=h_h,
                                 sl_p1=p_s, sl_v1=w/p_s, sl_h1=h_s, nB_p1=p_n, nB_v1=w/max(p_n,1e-9),
                                 herm_full=sl_h, sl_full=sl_s))
        print(f"  (18,1100) w={w:4.1f}: herm p1={p_h:5.2f} (v={w/p_h:.3f}, h={h_h:.3e}) | "
              f"sl p1={p_s:5.2f} (v={w/p_s:.3f}, h={h_s:.3e}) | dip_h={sl_h.get('rel_dip',0)*100:.1f}%", flush=True)

    # Path moving from (18, 1100) toward true m_sig=480 hw=2.5 CEP (11.19, 1039.7)!
    path_480 = []
    ps_p480 = np.concatenate([np.linspace(6.0, 60.0, 28), np.linspace(65.0, 320.0, 52)])
    for Tt, mut in [(18.0, 1100.0), (18.0, 1070.0), (18.0, 1050.0), (14.0, 1039.71), (11.69, 1039.71)]:
        yt, _ = m25.solve_eom(Tt, mut, [55.0, 15.0])
        gt, mt = fast_map_2f(m25, Tt, mut, yt, ps_p480, np.array([5.0, 15.0, 27.0]), vac_scheme='vs_msbar_o4', n_panel=24)
        res_p = dict(T=Tt, muB=mut, ml=mt['ml'], ev_soft=mt['ev_soft'])
        for iw, w in enumerate([5.0, 15.0, 27.0]):
            res_p[f"w={int(w)}_herm"] = analyze_slice_1d(ps_p480, gt['herm_crit0'][iw])
            res_p[f"w={int(w)}_sl"]   = analyze_slice_1d(ps_p480, gt['sigma_l'][iw])
        path_480.append(res_p)
    out['crossover_ridge_2f'] = dict(ml=float(ml25), mu_eff=float(me25), vF=vF25,
                                     ev_soft=meta_cx['ev_soft'], min_neg_im=float(np.nanmin(g_cx['min_neg_im'])),
                                     omega_scan=ridge_w_scan, approach_to_cep480=path_480)

    # ==========================================================================
    # POINT 3B-1: Approaching STABLY REACHABLE CEP adjacent to moat (m_sig=665, hw=1.0)
    # ==========================================================================
    print("\n=== POINT 3B-1: 2f QMV (h=7.5, m_sig=665, hw=1.0) Stably Reachable CEP Adjacent to Moat ===", flush=True)
    m665 = crm.PQMV2f(h=7.5, m_sig=665.0, h_w=1.0, use_poly=False, use_vac_pot=True)
    c665 = sf['qmv2f_moat_cep_scan']['msig=665_hw=1.0']
    mu665 = c665['muB_cep']
    ps_mc = np.concatenate([np.arange(1.0, 45.0, 0.5), np.arange(45.0, 342.5, 2.5)])
    ws_665 = np.array([0.05, 0.2, 0.5, 1.0, 2.0])
    ch2f = ['biorth_crit0', 'biorth_critp', 'herm_crit0', 'sigma_l', 'unmix_sl', 'nB_nB']
    for Tt in [40.0, 34.0, 30.0, 27.5, 26.2, 25.7]:
        yt, _ = m665.solve_eom(Tt, mu665, [45.0, 4.0])
        isg, nmin = crm.check_global_min_2f(m665, Tt, mu665, yt)
        gm, metm = fast_map_2f(m665, Tt, mu665, yt, ps_mc, ws_665, vac_scheme='vs_msbar_o4', n_panel=32, lc_margin=0.02)
        row_t = dict(T=Tt, dT=float(Tt - c665['T_cep']), muB=mu665, global_min=isg, ml=metm['ml'],
                     ev_soft=metm['ev_soft'], min_neg_im=float(np.nanmin(gm['min_neg_im'])), slices={})
        for iw, w in enumerate(ws_665):
            row_t['slices'][f"w={w}"] = {ch: analyze_slice_1d(ps_mc, gm[ch][iw]) for ch in ch2f}
        out['stable_moat_cep_665_2f'][f"T={Tt:.1f}"] = row_t
        s05 = row_t['slices']['w=0.5']['herm_crit0']; s005 = row_t['slices']['w=0.05']['herm_crit0']
        if s05['n_peaks'] >= 2:
            print(f"  m665 T={Tt:4.1f} (dT={Tt-c665['T_cep']:4.2f}, l0={metm['ev_soft']:6.0f}): w=0.5 p1={s05['p1']['pos']:5.2f}(v={0.5/s05['p1']['pos']:.4f},h={s05['p1']['h']:.2e}) p2={s05['p2']['pos']:5.1f}(h={s05['p2']['h']:.2e}) dip={s05['rel_dip']*100:.1f}%", flush=True)
        elif s005['n_peaks'] >= 2:
            print(f"  m665 T={Tt:4.1f} (dT={Tt-c665['T_cep']:4.2f}, l0={metm['ev_soft']:6.0f}): w=0.05 p1={s005['p1']['pos']:5.2f}(v={0.05/s005['p1']['pos']:.4f},h={s005['p1']['h']:.2e}) p2={s005['p2']['pos']:5.1f}(h={s005['p2']['h']:.2e}) dip={s005['rel_dip']*100:.1f}%", flush=True)
        else:
            print(f"  m665 T={Tt:4.1f} (dT={Tt-c665['T_cep']:4.2f}, l0={metm['ev_soft']:6.0f}): 1 pk only", flush=True)

    # ==========================================================================
    # POINT 3B-2: Approaching Preempted Moat-CEP in 2f QMV (h=7.5, m_sig=700, hw=1.0)
    # ==========================================================================
    print("\n=== POINT 3B-2: 2f QMV (h=7.5, m_sig=700, hw=1.0) Approaching Preempted Moat-CEP ===", flush=True)
    m700 = crm.PQMV2f(h=7.5, m_sig=700.0, h_w=1.0, use_poly=False, use_vac_pot=True)
    mc_info = sf['qmv2f_moat_cep_scan']['msig700_hw1_approach']
    mu700 = mc_info['muB']
    ws_mc = np.array([0.1, 0.2, 0.5, 1.0, 2.0, 5.0])
    npz_data['ps_mc_700'] = ps_mc
    for Tt in [30.0, 22.0, 18.0, 16.2, 15.6]:
        yt, _ = m700.solve_eom(Tt, mu700, [45.0, 4.0])
        isg, nmin = crm.check_global_min_2f(m700, Tt, mu700, yt)
        gm, metm = fast_map_2f(m700, Tt, mu700, yt, ps_mc, ws_mc, vac_scheme='vs_msbar_o4', n_panel=36, lc_margin=0.05)
        st_rec = mc_info['curves'][f"T={Tt:.1f}"]
        row_t = dict(T=Tt, muB=mu700, global_min=isg, n_local_min=nmin, ml=metm['ml'],
                     l0_m=st_rec['l0_m'], lmin_m=st_rec['lmin_m'], pM_m=st_rec['pM_m'],
                     Zm=st_rec['Zm'], Zu=st_rec['Zu'],
                     min_neg_im=float(np.nanmin(gm['min_neg_im'])), slices={})
        for iw, w in enumerate(ws_mc):
            wtag = f"w={w}"
            row_t['slices'][wtag] = {ch: analyze_slice_1d(ps_mc, gm[ch][iw]) for ch in ch2f}
            if w in (0.1, 0.5):
                for ch in ['biorth_crit0', 'herm_crit0', 'sigma_l', 'unmix_sl', 'nB_nB']:
                    npz_data[f"MC700_T{str(Tt).replace('.','p')}_w{str(w).replace('.','p')}_{ch}"] = gm[ch][iw]
        out['moat_cep_approach_2f'][f"T={Tt:.1f}"] = row_t
        s05 = row_t['slices']['w=0.5']['herm_crit0']
        s05_sl = row_t['slices']['w=0.5']['sigma_l']
        p1_h = s05['p1']['pos'] if s05['n_peaks'] >= 2 else 0.0
        h1_h = s05['p1']['h'] if s05['n_peaks'] >= 2 else 0.0
        p2_h = s05['p2']['pos'] if s05['n_peaks'] >= 2 else 0.0
        h2_h = s05['p2']['h'] if s05['n_peaks'] >= 2 else 0.0
        print(f"  T={Tt:4.1f} (glob={isg}, l0={st_rec['l0_m']:6.0f}, lmin={st_rec['lmin_m']:5.0f}): "
              f"w=0.5 p1={p1_h:5.2f}(v={0.5/max(p1_h,1e-9):.4f},h={h1_h:.2e}) p2={p2_h:5.1f}(h={h2_h:.2e}) "
              f"dip[h={s05.get('rel_dip',0)*100:.1f}%, sl={s05_sl.get('rel_dip',0)*100:.1f}%] min_nim={row_t['min_neg_im']:.2e}", flush=True)

    # 2D zoom map of m_sig=700, hw=1.0 at T=18.0, muB=1087.9 (for Fig 2 Col 3 + fixed-|p| audit!)
    print("\n=== 2D ZOOM: 2f QMV (h=7.5, m_sig=700, hw=1.0, T=18.0, muB=1087.9) ===", flush=True)
    y18_700, _ = m700.solve_eom(18.0, mu700, [45.0, 4.0])
    ps_z7 = np.concatenate([np.linspace(2.0, 40.0, 20), np.linspace(45.0, 320.0, 56)])
    ws_z7 = np.concatenate([np.linspace(0.2, 4.0, 20), np.linspace(4.5, 25.0, 42)])
    gz7, metaz7 = fast_map_2f(m700, 18.0, mu700, y18_700, ps_z7, ws_z7, vac_scheme='vs_msbar_o4', n_panel=32, lc_margin=0.1)
    npz_data['ps_zoom700'] = ps_z7; npz_data['ws_zoom700'] = ws_z7
    for ch in ch2f:
        npz_data[f"Z700_{ch}"] = gz7[ch]
        an = sp.analyze_double_peaks(gz7, ps_z7, ws_z7, ch)
        out['zoom_mc_2f'][ch] = dict(global_max=an['global_max'], peaks_2d=an['peaks_2d'],
                                     n_multi_p=an['n_multi_p'], best_multi_p=an['best_multi_p'],
                                     best_multi_w=an['best_multi_w'])
    out['zoom_mc_2f']['min_neg_im'] = float(np.nanmin(gz7['min_neg_im']))
    print(f"  Z700 min_neg_im = {out['zoom_mc_2f']['min_neg_im']:.3e}, multi_p(herm)={out['zoom_mc_2f']['herm_crit0']['n_multi_p']}", flush=True)

    # Unmixed hw=0.0 baseline for m_sig=700 approaching CEP (36.91, 1037.3)
    m700_0 = crm.PQMV2f(h=7.5, m_sig=700.0, h_w=0.0, use_poly=False, use_vac_pot=True)
    mu700_0 = sf['qmv2f_moat_cep_scan']['msig=700_hw=0.0']['muB_cep']
    for Tt in [50.0, 42.0, 39.0, 37.5]:
        yt, _ = m700_0.solve_eom(Tt, mu700_0, [45.0])
        g0, m0 = fast_map_2f(m700_0, Tt, mu700_0, yt, ps_mc, np.array([0.5, 1.0, 2.0, 5.0]), vac_scheme='vs_msbar_o4', n_panel=32, lc_margin=0.05)
        out['moat_cep_hw0_2f'][f"T={Tt:.1f}"] = dict(
            T=Tt, muB=mu700_0, ml=m0['ml'], ev_soft=m0['ev_soft'],
            w05=analyze_slice_1d(ps_mc, g0['sigma_l'][0]),
            w10=analyze_slice_1d(ps_mc, g0['sigma_l'][1]),
        )

    # Renormalization robustness of BOTH moat-CEP (m_sig=700, w=0.5) & crossover (m_sig=480, w=27)
    print("\n=== RENORMALIZATION ROBUSTNESS ===", flush=True)
    ps_rr7 = np.concatenate([np.arange(1.0, 45.0, 1.0), np.arange(45.0, 341.0, 5.0)])
    ps_rr4 = np.arange(30.0, 341.0, 5.0)
    ren7 = {}; ren4 = {}
    for sch, Mr in [('vs_msbar_o4', 300.0), ('cao_vac', 300.0), ('msbar', 300.0), ('vs_msbar', 300.0), ('cutoff3d', 900.0)]:
        g7, _ = fast_map_2f(m700, 18.0, mu700, y18_700, ps_rr7, np.array([0.5]), vac_scheme=sch, M_ren=Mr, n_panel=36, lc_margin=0.05)
        ren7[f"{sch}_{int(Mr)}"] = {ch: analyze_slice_1d(ps_rr7, g7[ch][0]) for ch in ['biorth_crit0', 'herm_crit0', 'sigma_l', 'nB_nB']}
        g4, _ = fast_map_2f(m25, 18.0, 1100.0, y25, ps_rr4, np.array([27.0]), vac_scheme=sch, M_ren=Mr, n_panel=36)
        ren4[f"{sch}_{int(Mr)}"] = {ch: analyze_slice_1d(ps_rr4, g4[ch][0]) for ch in ['biorth_crit0', 'herm_crit0', 'sigma_l', 'unmix_sl', 'nB_nB']}
        print(f"  {sch}_{int(Mr):4d}: moatCEP700 dip_h={ren7[f'{sch}_{int(Mr)}']['herm_crit0'].get('rel_dip',0)*100:5.1f}% | "
              f"cx480 dip_h={ren4[f'{sch}_{int(Mr)}']['herm_crit0'].get('rel_dip',0)*100:5.1f}%", flush=True)
    out['double_peak_renorm'] = dict(moat_cep_700_T18_w05=ren7, crossover_480_T18_w27=ren4)

    # Grid-spacing & quadrature convergence on moat-CEP (m_sig=700, T=18, w=0.5)
    print("\n=== GRID & QUADRATURE CONVERGENCE (m_sig=700, T=18, muB=1087.9, w=0.5 MeV) ===", flush=True)
    for dp_lo, dp_hi, np_ in [(2.0, 10.0, 24), (1.0, 5.0, 36), (0.5, 2.5, 48), (0.5, 2.5, 96)]:
        pg = np.concatenate([np.arange(1.0, 45.0, dp_lo), np.arange(45.0, 340.1, dp_hi)])
        gg, _ = fast_map_2f(m700, 18.0, mu700, y18_700, pg, np.array([0.5]), vac_scheme='vs_msbar_o4', n_panel=np_, lc_margin=0.05)
        res_s = {ch: analyze_slice_1d(pg, gg[ch][0]) for ch in ['biorth_crit0', 'herm_crit0', 'sigma_l', 'nB_nB']}
        key = f"dp={dp_lo}/{dp_hi}_np={np_}"
        out['grid_conv_mc_2f'][key] = res_s
        rh = res_s['herm_crit0']; rs_ = res_s['sigma_l']
        print(f"  {key:18s}: herm p1={rh['p1']['pos']:.3f} p2={rh['p2']['pos']:.2f} dip={rh['rel_dip']:.5f} | "
              f"sl p1={rs_['p1']['pos']:.3f} p2={rs_['p2']['pos']:.2f} dip={rs_['rel_dip']:.5f}", flush=True)

    # ==========================================================================
    # TIMELIKE CHECK, POSITIVITY AUDIT, AND CONVERGENCE AT CORRECTED 2+1f CEP
    # ==========================================================================
    print("\n=== TIMELIKE CHECK (omega > p + 2, corrected 2+1f hw=2.0 dT=0.5) ===", flush=True)
    H0, _, _, _ = mod2.static_hessian_5x5(c2['T_cep'] + 0.5, c2['muB_cep'], y2, gs=1.954)
    _, r0, l0, u0 = sp._soft_biorth_vec(H0)
    for p_tl in [0.0, 150.0]:
        ws_tl = np.linspace(p_tl + 3.0, 900.0, 110)
        r_sl = []; r_pi = []; nim_all = []; nim_m3 = []
        for w in ws_tl:
            d = sp.compute_spectral_point(mod2, w, p_tl, c2['T_cep'] + 0.5, c2['muB_cep'], y2,
                                          H0, r0, l0, u0, gs=1.954, vac_scheme='msbar', n_panel=32)
            r_sl.append(d['sigma_l']); r_pi.append(d['unmix_pi']); nim_all.append(d['min_neg_im'])
            G2, _, _, _, _ = mod2.gamma2_matrix(w, p_tl, c2['T_cep'] + 0.5, c2['muB_cep'], y2, gs=1.954, vac_scheme='msbar', n_panel=32)
            nim_m3.append(float(np.min(np.linalg.eigvalsh(-np.imag((sp.D_E2M @ (G2 - H0) @ sp.D_E2M)[:3, :3])))))
        ml_v = 0.5 * mod2.gm * y2[0]; w_th = float(np.sqrt(p_tl**2 + 4*ml_v**2))
        out['timelike'][f"p={p_tl:.0f}"] = dict(
            ml=float(ml_v), w_qqbar_threshold=w_th,
            max_sigma_l=dict(omega=float(ws_tl[np.argmax(r_sl)]), height=float(np.max(r_sl))),
            max_pi=dict(omega=float(ws_tl[np.argmax(r_pi)]), height=float(np.max(r_pi))),
            min_neg_im_5x5=float(np.min(nim_all)), min_neg_im_mat3=float(np.min(nim_m3)),
        )
        print(f"  p={p_tl:3.0f} (2q_th={w_th:.1f}): max_sl={out['timelike'][f'p={p_tl:.0f}']['max_sigma_l']}, min_nim3={min(nim_m3):.2e}", flush=True)

    # POSITIVITY AUDIT
    G2_a, _, _, _, _ = mod2.gamma2_matrix(50.0, 150.0, c2['T_cep'] + 0.5, c2['muB_cep'], y2, gs=1.954, vac_scheme='vs_msbar_o4', n_panel=48)
    nim_dyn = -np.imag(sp.D_E2M @ (G2_a - H0) @ sp.D_E2M)
    nim_raw = -np.imag(sp.D_E2M @ G2_a @ sp.D_E2M)
    G2_b, _, _, _, _ = mod2.gamma2_matrix(0.72, 8.0, c2['T_cep'] + 0.5, c2['muB_cep'], y2, gs=1.954, vac_scheme='vs_msbar_o4', n_panel=48)
    nim_dyn_low = -np.imag(sp.D_E2M @ (G2_b - H0) @ sp.D_E2M)
    out['positivity_audit'] = dict(
        pqmv21_point="corrected hw=2.0, dT=0.5, w=50, p=150",
        eig_dyn_full5=np.linalg.eigvalsh(nim_dyn).tolist(),
        eig_dyn_mat3=np.linalg.eigvalsh(nim_dyn[:3, :3]).tolist(),
        eig_dyn_poly2=np.linalg.eigvalsh(nim_dyn[3:, 3:]).tolist(),
        eig_dyn_low_poly2=np.linalg.eigvalsh(nim_dyn_low[3:, 3:]).tolist(),
        eig_raw_full5=np.linalg.eigvalsh(nim_raw).tolist(),
        H0_34_imag=float(np.imag(H0[3, 4])),
        qmv2f_moat_cep_min_neg_im_zoom=float(np.nanmin(gz7['min_neg_im'])),
        qmv2f_cx_min_neg_im=float(np.nanmin(g_cx['min_neg_im'])),
    )
    print("  Positivity audit 2+1f (50,150) eig_dyn_full5 =", np.round(out['positivity_audit']['eig_dyn_full5'], 1))

    # CONVERGENCE TABLES (n_panel & eps at corrected 2+1f (50,150) and 2f moat-CEP (0.5, 245))
    print("\n=== CONVERGENCE TABLES (one size beyond!) ===", flush=True)
    ref_21 = sp.compute_spectral_point(mod2, 50.0, 150.0, c2['T_cep'] + 0.5, c2['muB_cep'], y2,
                                       H0, r0, l0, u0, gs=1.954, vac_scheme='vs_msbar_o4', eps=0.0, n_panel=96)
    c21_n = []; c21_e = []
    for np_ in [16, 24, 32, 48, 64, 96]:
        dd = sp.compute_spectral_point(mod2, 50.0, 150.0, c2['T_cep'] + 0.5, c2['muB_cep'], y2,
                                       H0, r0, l0, u0, gs=1.954, vac_scheme='vs_msbar_o4', eps=0.0, n_panel=np_)
        c21_n.append(dict(n_panel=np_, biorth_crit0=dd['biorth_crit0'], sigma_l=dd['sigma_l'], nB_nB=dd['nB_nB'],
                          rel_sl=abs(dd['sigma_l']-ref_21['sigma_l'])/abs(ref_21['sigma_l'])))
    for ep in [1.0, 0.1, 0.01, 0.001, 0.0]:
        dd = sp.compute_spectral_point(mod2, 50.0, 150.0, c2['T_cep'] + 0.5, c2['muB_cep'], y2,
                                       H0, r0, l0, u0, gs=1.954, vac_scheme='vs_msbar_o4', eps=ep, n_panel=64)
        c21_e.append(dict(eps=ep, biorth_crit0=dd['biorth_crit0'], sigma_l=dd['sigma_l'],
                          rel_sl=abs(dd['sigma_l']-ref_21['sigma_l'])/abs(ref_21['sigma_l'])))
    c2f_n = []; c2f_e = []
    gref, _ = fast_map_2f(m700, 18.0, mu700, y18_700, np.array([245.0]), np.array([0.5]), eps=0.0, n_panel=96, lc_margin=0.05)
    ref_sl = float(gref['sigma_l'][0, 0])
    for np_ in [16, 24, 36, 48, 64, 96]:
        gt, _ = fast_map_2f(m700, 18.0, mu700, y18_700, np.array([245.0]), np.array([0.5]), eps=0.0, n_panel=np_, lc_margin=0.05)
        v = float(gt['sigma_l'][0, 0])
        c2f_n.append(dict(n_panel=np_, sigma_l=v, rel_sl=abs(v-ref_sl)/abs(ref_sl)))
    for ep in [1.0, 0.1, 0.01, 0.001, 0.0]:
        gt, _ = fast_map_2f(m700, 18.0, mu700, y18_700, np.array([245.0]), np.array([0.5]), eps=ep, n_panel=64, lc_margin=0.05)
        v = float(gt['sigma_l'][0, 0])
        c2f_e.append(dict(eps=ep, sigma_l=v, rel_sl=abs(v-ref_sl)/abs(ref_sl)))
    out['convergence'] = dict(pqmv21_n_panel=c21_n, pqmv21_eps=c21_e, qmv2f_moat_n_panel=c2f_n, qmv2f_moat_eps=c2f_e)
    print("  2+1f n_panel rel_sl:", [(d['n_panel'], f"{d['rel_sl']:.2e}") for d in c21_n])
    print("  2f700 n_panel rel_sl:", [(d['n_panel'], f"{d['rel_sl']:.2e}") for d in c2f_n])

    dst_j = os.path.join(HERE, 'final_spectra.json')
    dst_z = os.path.join(HERE, 'final_grids.npz')
    with open(dst_j, 'w') as f:
        json.dump(out, f, indent=2)
    np.savez_compressed(dst_z, **npz_data)
    print(f"\nDONE in {time.time()-t0:.1f} s -> {dst_j}, {dst_z}", flush=True)

if __name__ == '__main__':
    main()
