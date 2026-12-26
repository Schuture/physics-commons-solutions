"""Final real-time spacelike & timelike spectral analysis, double-peak ultra-fine zoom,
renormalization robustness, positivity audit, and convergence driver for PC-003743.

Reads static_results.json and static_final.json from the same directory, uses the
verified baryon-number vertex v_mu = [2 h_l B_S0, h_s B_S0, -i h_w chi_0, -i g_s chi_3, -i g_s chi_8],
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

pl.K_GRID, pl.MEAS = pl.make_k_quad(300.0, 96)

def fast_map_21f(mod, T, muB, y, ps, ws, gs=1.954, vac_scheme='vs_msbar_o4',
                 M_ren=650.0, w0_kinetic=False, eps=0.0, n_panel=24):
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
            if w <= 0.0 or w >= p - 0.5: continue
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
                M_ren=650.0, w0_kinetic=False, eps=0.0, n_panel=24):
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
            if w <= 0.0 or w >= p - 0.5: continue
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
    # Sort top 2 peaks by position (left = low, right = high)
    t2 = sorted(pks[:2], key=lambda t: t[0])
    i1, i2 = sorted([t2[0][2], t2[1][2]])
    valley = float(np.nanmin(y[i1:i2+1]))
    val_x = float(x[i1 + int(np.nanargmin(y[i1:i2+1]))])
    hmin = min(t2[0][1], t2[1][1])
    rel_dip = (hmin - valley) / max(hmin, 1e-30)
    # Approximate half-height widths (or valley-baseline widths if valley > h/2)
    def half_width(idx, h_pk):
        half = 0.5 * h_pk
        l = idx
        while l > 0 and np.isfinite(y[l-1]) and y[l-1] > half:
            l -= 1
        r = idx
        while r < len(y) - 1 and np.isfinite(y[r+1]) and y[r+1] > half:
            r += 1
        return float(x[r] - x[l])
    return dict(
        n_peaks=len(pks),
        p1=dict(pos=t2[0][0], h=t2[0][1], fwhm_approx=half_width(t2[0][2], t2[0][1])),
        p2=dict(pos=t2[1][0], h=t2[1][1], fwhm_approx=half_width(t2[1][2], t2[1][1])),
        valley=dict(pos=val_x, h=valley),
        rel_dip=float(rel_dip),
    )

def main():
    t0 = time.time()
    sr = json.load(open(os.path.join(HERE, 'static_results.json')))
    sf = json.load(open(os.path.join(HERE, 'static_final.json')))
    out = {'regime_A': {}, 'regime_B': {}, 'regime_C': {}, 'zoom_2f_hw25': {},
           'zoom_2f_hw10': {}, 'double_peak_renorm': {}, 'grid_conv_2f': {},
           'timelike': {}, 'positivity_audit': {}, 'convergence': {}}
    npz_data = {}

    ps_grid = np.linspace(15.0, 495.0, 33)
    ws_grid = np.linspace(3.0, 357.0, 60)
    npz_data['ps_grid'] = ps_grid
    npz_data['ws_grid'] = ws_grid

    # REGIME A: 2+1f PQMV near CEP (corrected nB_nB!)
    print("=== REGIME A: 2+1f PQMV (gm=5.756, gs=1.954, vs_msbar_o4) ===", flush=True)
    ch21 = ['biorth_crit0', 'biorth_critp', 'herm_crit0', 'sigma_l', 'unmix_sl', 'density_3x3', 'poly_4x4', 'nB_nB', 'unmix_pi']
    for hw_s in ['0.0', '1.0', '2.0']:
        hw = float(hw_s); c = sr['ceps'][hw_s]
        mod = pl.PQMV21(m_f500=475, h_w=hw, pot='log', T0_mode='sww')
        for dT in [0.5, 5.0]:
            T_pt = c['T_cep'] + dT; muB = c['muB_cep']
            y_pt = mod.solve_eom(T_pt, muB, init=c['y_cep'], multi_start=False)['y']
            g, meta = fast_map_21f(mod, T_pt, muB, y_pt, ps_grid, ws_grid, gs=1.954, vac_scheme='vs_msbar_o4', n_panel=24)
            tag = f"hw={hw_s}_dT={dT}"
            out['regime_A'][tag] = rs.summarize_map(f"2+1f {tag} (T={T_pt:.1f},muB={muB:.1f})", g, meta, ps_grid, ws_grid, ch21)
            for ch in ['biorth_crit0', 'herm_crit0', 'sigma_l', 'unmix_sl', 'nB_nB', 'unmix_pi']:
                npz_data[f"A_{tag}_{ch}"] = g[ch]

    # REGIME B: 2+1f PQMV deep moat points
    print("\n=== REGIME B: 2+1f PQMV deep moat points ===", flush=True)
    pts_b = [
        ("hw=0.0_T60_mu1000", 475, 0.0, 60.0, 1000.0),
        ("hw=1.0_T60_mu1000", 475, 1.0, 60.0, 1000.0),
        ("hw=0.0_T45_mu1050", 475, 0.0, 45.0, 1050.0),
        ("mf400_hw=0.0_T50_mu1000", 400, 0.0, 50.0, 1000.0),
    ]
    for tag, mf, hw, T_pt, muB in pts_b:
        mod = pl.PQMV21(m_f500=mf, h_w=hw, pot='log', T0_mode='sww')
        y_pt = mod.solve_eom(T_pt, muB, init=[10.0, 75.0, 0.35, 0.42, 4.0*hw], multi_start=True)['y']
        g, meta = fast_map_21f(mod, T_pt, muB, y_pt, ps_grid, ws_grid, gs=1.954, vac_scheme='vs_msbar_o4', n_panel=24)
        out['regime_B'][tag] = rs.summarize_map(f"2+1f moat {tag}", g, meta, ps_grid, ws_grid, ch21)
        for ch in ['biorth_crit0', 'herm_crit0', 'sigma_l', 'unmix_sl', 'nB_nB', 'unmix_pi']:
            npz_data[f"B_{tag}_{ch}"] = g[ch]

    # Also test higher-gm 2+1f CEP if found in static_final.json
    if sf.get('gm_sensitivity'):
        print("\n=== REGIME B2: 2+1f higher-gm near CEP ===", flush=True)
        for gkey, gval in sf['gm_sensitivity'].items():
            if gval and gval['full5']['Z_perp'] < 0.15:
                gm = float(gkey.split('_')[0].split('=')[1])
                hw = float(gkey.split('_')[1].split('=')[1])
                mod = pl.PQMV21(m_f500=475, h_w=hw, pot='log', T0_mode='sww', gm_override=gm)
                T_pt = gval['T_cep'] + 0.5; muB = gval['muB_cep']
                y_pt = mod.solve_eom(T_pt, muB, init=gval['y_cep'], multi_start=False)['y']
                g, meta = fast_map_21f(mod, T_pt, muB, y_pt, ps_grid, ws_grid, gs=1.954, vac_scheme='vs_msbar_o4', n_panel=24)
                out['regime_B'][f"gmCEP_{gkey}"] = rs.summarize_map(f"2+1f {gkey} dT=0.5", g, meta, ps_grid, ws_grid, ch21)

    # REGIME C: 2f QMV (corrected nB_nB!)
    print("\n=== REGIME C: 2f QMV (corrected nB_nB) ===", flush=True)
    ch2f = ['biorth_crit0', 'biorth_critp', 'herm_crit0', 'sigma_l', 'unmix_sl', 'nB_nB']
    pts_c = [
        ("hw=0.0_T31_mu877",   6.5, 0.0, 31.2,  877.3),
        ("hw=1.0_T18_mu1000",  7.5, 1.0, 18.0, 1000.0),
        ("hw=1.8_T18_mu1000",  7.5, 1.8, 18.0, 1000.0),
        ("hw=2.5_T6_mu1050",   7.5, 2.5,  6.0, 1050.0),
        ("hw=2.5_T10_mu1045",  7.5, 2.5, 10.0, 1045.0),
        ("hw=2.5_T18_mu1050",  7.5, 2.5, 18.0, 1050.0),
        ("hw=2.5_T18_mu1100",  7.5, 2.5, 18.0, 1100.0),
    ]
    # Also add near-CEP of 2f QMV hw=2.5 if found in static_final.json!
    q25 = sf.get('qmv2f_scan', {}).get('hw=2.5')
    if q25 is not None:
        pts_c.append(("hw=2.5_CEP_dT05", 7.5, 2.5, q25['T_cep'] + 0.5, q25['muB_cep']))
        pts_c.append(("hw=2.5_CEP_dT3",  7.5, 2.5, q25['T_cep'] + 3.0, q25['muB_cep']))
    for tag, hh, hw, T_pt, muB in pts_c:
        m2 = crm.PQMV2f(h=hh, h_w=hw, use_poly=False, use_vac_pot=True)
        y_pt, _ = m2.solve_eom(T_pt, muB, [45.0] + ([3.0] if hw > 0 else []))
        # Audit whether y_pt is the global minimum of Omega(s, w0(s))!
        from scipy import optimize as _opt
        ss_chk = np.linspace(2.0, 94.0, 47)
        def _w_s(sv):
            if hw == 0: return 0.0
            return _opt.root_scalar(lambda w: -m2.m_w**2*w - hw*2.0*pl.quark_1f(0.5*hh*sv, muB/3.0-hw*w, T_pt, 1.0, 1.0)[2],
                                    bracket=[-1.0, 50.0]).root
        oms_chk = np.array([m2.omega(sv, 1.0, 1.0, _w_s(sv), T_pt, muB) for sv in ss_chk])
        om_y = m2.omega(y_pt[0], 1.0, 1.0, y_pt[3], T_pt, muB)
        is_glob = bool(om_y <= float(np.min(oms_chk)) + 5e3)
        g, meta = fast_map_2f(m2, T_pt, muB, y_pt, ps_grid, ws_grid, vac_scheme='vs_msbar_o4', n_panel=24)
        meta['is_global_min'] = is_glob
        out['regime_C'][tag] = rs.summarize_map(f"2f {tag} (h={hh},ml={meta['ml']:.1f},glob={is_glob})", g, meta, ps_grid, ws_grid, ch2f)
        for ch in ['biorth_crit0', 'herm_crit0', 'sigma_l', 'unmix_sl', 'nB_nB']:
            npz_data[f"C_{tag}_{ch}"] = g[ch]

    # ULTRA-FINE 2D ZOOM on 2f QMV h=7.5, hw=2.5, T=18, muB=1100 (dp=5, dw=2, n_panel=36)!
    print("\n=== ZOOM: 2f QMV h=7.5, hw=2.5, T=18, muB=1100 (dp=5, dw=2, n_panel=36) ===", flush=True)
    m25 = crm.PQMV2f(h=7.5, h_w=2.5, use_poly=False, use_vac_pot=True)
    y25, _ = m25.solve_eom(18.0, 1100.0, [45.0, 3.0])
    ps_z = np.arange(10.0, 321.0, 5.0)
    ws_z = np.arange(2.0, 121.0, 2.0)
    gz, metaz = fast_map_2f(m25, 18.0, 1100.0, y25, ps_z, ws_z, vac_scheme='vs_msbar_o4', n_panel=36)
    npz_data['ps_zoom'] = ps_z; npz_data['ws_zoom'] = ws_z
    for ch in ch2f:
        npz_data[f"Z25_{ch}"] = gz[ch]
        an = sp.analyze_double_peaks(gz, ps_z, ws_z, ch)
        # Extract fixed-omega slices at w=20, 26, 28, 34 MeV
        slices_w = {}
        for wt in [20.0, 26.0, 28.0, 34.0]:
            iw = int(np.argmin(np.abs(ws_z - wt)))
            slices_w[f"w={ws_z[iw]:.0f}"] = analyze_slice_1d(ps_z, gz[ch][iw, :])
        out['zoom_2f_hw25'][ch] = dict(meta=metaz if ch=='biorth_crit0' else None,
                                       global_max=an['global_max'], peaks_2d=an['peaks_2d'],
                                       best_multi_w=an['best_multi_w'], best_multi_p=an['best_multi_p'],
                                       slices_w=slices_w)
        pk_str = [(round(d['omega'],1), round(d['p'],1), f"{d['height']:.2e}") for d in an['peaks_2d'][:3]]
        print(f"  [{ch:12s}] 2D_pks={len(an['peaks_2d'])} {pk_str} | "
              f"w=26: {slices_w['w=26'].get('p1',{}).get('pos',None)} & {slices_w['w=26'].get('p2',{}).get('pos',None)} dip={slices_w['w=26'].get('rel_dip',0):.3f}", flush=True)
    print(f"  min_eig(-Im G2_M) over ENTIRE zoom grid = {np.nanmin(gz['min_neg_im']):.3e}", flush=True)
    out['zoom_2f_hw25']['min_neg_im'] = float(np.nanmin(gz['min_neg_im']))

    # Also fixed-w=27 fine slice for 2f QMV h=7.5, hw=1.0, T=18, muB=1000 (dp=2.5, n_panel=48)
    print("\n=== ZOOM: 2f QMV h=7.5, hw=1.0, T=18, muB=1000 (w=27, dp=2.5, n_panel=48) ===", flush=True)
    m10 = crm.PQMV2f(h=7.5, h_w=1.0, use_poly=False, use_vac_pot=True)
    y10, _ = m10.solve_eom(18.0, 1000.0, [45.0, 3.0])
    ps_f = np.arange(15.0, 361.0, 2.5)
    g10, meta10 = fast_map_2f(m10, 18.0, 1000.0, y10, ps_f, np.array([27.0]), vac_scheme='vs_msbar_o4', n_panel=48)
    npz_data['ps_fine_hw10'] = ps_f
    for ch in ch2f:
        npz_data[f"S10_w27_{ch}"] = g10[ch][0, :]
        out['zoom_2f_hw10'][ch] = analyze_slice_1d(ps_f, g10[ch][0, :])
        d = out['zoom_2f_hw10'][ch]
        print(f"  [{ch:12s}] n={d['n_peaks']} p1={d.get('p1',{}).get('pos',None)} p2={d.get('p2',{}).get('pos',None)} dip={d.get('rel_dip',0):.3f}", flush=True)

    # GRID-SPACING & QUADRATURE CONVERGENCE on 2f hw=2.5, w=27 MeV slice!
    print("\n=== GRID & QUADRATURE CONVERGENCE (2f hw=2.5, T=18, muB=1100, w=27 MeV) ===", flush=True)
    for dp, np_ in [(15.0, 24), (10.0, 36), (5.0, 48), (2.5, 48), (2.5, 96)]:
        pg = np.arange(30.0, 316.0, dp)
        gg, _ = fast_map_2f(m25, 18.0, 1100.0, y25, pg, np.array([27.0]), vac_scheme='vs_msbar_o4', n_panel=np_)
        res_s = {ch: analyze_slice_1d(pg, gg[ch][0, :]) for ch in ['biorth_crit0', 'herm_crit0', 'sigma_l', 'unmix_sl', 'nB_nB']}
        key = f"dp={dp}_np={np_}"
        out['grid_conv_2f'][key] = res_s
        if dp == 2.5 and np_ == 48:
            npz_data['ps_fine_hw25'] = pg
            for ch in ['biorth_crit0', 'herm_crit0', 'sigma_l', 'unmix_sl', 'nB_nB']:
                npz_data[f"S25_w27_{ch}"] = gg[ch][0, :]
        rs_h = res_s['herm_crit0']; rs_s = res_s['sigma_l']
        print(f"  {key:14s}: herm p1={rs_h.get('p1',{}).get('pos',0):.2f} p2={rs_h.get('p2',{}).get('pos',0):.2f} dip={rs_h.get('rel_dip',0):.4f} | "
              f"sl p1={rs_s.get('p1',{}).get('pos',0):.2f} p2={rs_s.get('p2',{}).get('pos',0):.2f} dip={rs_s.get('rel_dip',0):.4f} | "
              f"unmix_n={res_s['unmix_sl']['n_peaks']} | nB_n={res_s['nB_nB']['n_peaks']}", flush=True)

    # RENORMALIZATION ROBUSTNESS of the double peak (2f hw=2.5, T=18, muB=1100, w=27 MeV)
    print("\n=== RENORMALIZATION ROBUSTNESS of double peak (2f hw=2.5, w=27 MeV) ===", flush=True)
    ps_rr = np.arange(30.0, 341.0, 5.0)
    for sch, Mr in [('vs_msbar_o4', 300.0), ('cao_vac', 300.0), ('msbar', 300.0), ('vs_msbar', 300.0), ('cutoff3d', 900.0)]:
        gr, _ = fast_map_2f(m25, 18.0, 1100.0, y25, ps_rr, np.array([27.0]), vac_scheme=sch, M_ren=Mr, n_panel=36)
        rr = {ch: analyze_slice_1d(ps_rr, gr[ch][0, :]) for ch in ['biorth_crit0', 'herm_crit0', 'sigma_l', 'unmix_sl', 'nB_nB']}
        out['double_peak_renorm'][f"{sch}_{int(Mr)}"] = rr
        rs_h = rr['herm_crit0']; rs_s = rr['sigma_l']
        print(f"  {sch}_{int(Mr):4d}: herm_n={rs_h['n_peaks']} p1={rs_h.get('p1',{}).get('pos',0):.1f} p2={rs_h.get('p2',{}).get('pos',0):.1f} dip={rs_h.get('rel_dip',0):.3f} | "
              f"sl_n={rs_s['n_peaks']} dip={rs_s.get('rel_dip',0):.3f}", flush=True)

    # TIMELIKE CHECK (strictly omega > p + 2!)
    print("\n=== TIMELIKE CHECK (omega > p + 2, 2+1f PQMV hw=2.0 dT=0.5) ===", flush=True)
    c2 = sr['ceps']['2.0']; mod2 = pl.PQMV21(m_f500=475, h_w=2.0, pot='log', T0_mode='sww')
    y2 = mod2.solve_eom(c2['T_cep'] + 0.5, c2['muB_cep'], init=c2['y_cep'], multi_start=False)['y']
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
        print(f"  p={p_tl:3.0f} (2q_th={w_th:.1f}): max_sl={out['timelike'][f'p={p_tl:.0f}']['max_sigma_l']}, "
              f"max_pi={out['timelike'][f'p={p_tl:.0f}']['max_pi']}, min_nim5={min(nim_all):.2e}, min_nim3={min(nim_m3):.2e}", flush=True)

    # POSITIVITY AUDIT (explicit dynamical absorptive part -Im[D_phys (G2 - H0) D_phys]
    # vs raw -Im[D_phys G2 D_phys], separating static non-Hermitian H0[3,4]!)
    G2_a, _, _, _, _ = mod2.gamma2_matrix(50.0, 150.0, c2['T_cep'] + 0.5, c2['muB_cep'], y2, gs=1.954, vac_scheme='vs_msbar_o4', n_panel=48)
    nim_dyn = -np.imag(sp.D_E2M @ (G2_a - H0) @ sp.D_E2M)
    nim_raw = -np.imag(sp.D_E2M @ G2_a @ sp.D_E2M)
    G2_b, _, _, _, _ = mod2.gamma2_matrix(3.0, 30.0, c2['T_cep'] + 0.5, c2['muB_cep'], y2, gs=1.954, vac_scheme='vs_msbar_o4', n_panel=48)
    nim_dyn_3 = -np.imag(sp.D_E2M @ (G2_b - H0) @ sp.D_E2M)
    out['positivity_audit'] = dict(
        pqmv21_point="hw=2.0, dT=0.5, w=50, p=150",
        eig_dyn_full5=np.linalg.eigvalsh(nim_dyn).tolist(),
        eig_dyn_mat3=np.linalg.eigvalsh(nim_dyn[:3, :3]).tolist(),
        eig_dyn_poly2=np.linalg.eigvalsh(nim_dyn[3:, 3:]).tolist(),
        eig_dyn_3_30_poly2=np.linalg.eigvalsh(nim_dyn_3[3:, 3:]).tolist(),
        eig_raw_full5=np.linalg.eigvalsh(nim_raw).tolist(),
        H0_34_imag=float(np.imag(H0[3, 4])),
        qmv2f_min_neg_im_zoom=float(np.nanmin(gz['min_neg_im'])),
    )
    print("\n=== POSITIVITY AUDIT (D_phys = diag(1,1,i,i,i), dynamical G2-H0) ===", flush=True)
    print("  2+1f (50,150) eig_dyn_full5 =", np.round(out['positivity_audit']['eig_dyn_full5'], 1))
    print("  2+1f (50,150) eig_dyn_poly2 =", np.round(out['positivity_audit']['eig_dyn_poly2'], 1))
    print("  2+1f (3,30)   eig_dyn_poly2 =", np.round(out['positivity_audit']['eig_dyn_3_30_poly2'], 1))
    print("  2+1f (50,150) H0[3,4].imag  =", round(out['positivity_audit']['H0_34_imag'], 1), "| eig_raw_full5 =", np.round(out['positivity_audit']['eig_raw_full5'], 1))
    print("  2f QMV zoom min_eig =", out['positivity_audit']['qmv2f_min_neg_im_zoom'])

    # CONVERGENCE (n_panel & eps) at BOTH 2+1f (50, 150) AND 2f double-peak (27, 44) & (27, 241)!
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
    # 2f double-peak (w=27, p=241) eps & n_panel convergence
    c2f_n = []; c2f_e = []
    gref, _ = fast_map_2f(m25, 18.0, 1100.0, y25, np.array([241.0]), np.array([27.0]), eps=0.0, n_panel=96)
    ref_sl = float(gref['sigma_l'][0, 0])
    for np_ in [16, 24, 36, 48, 64, 96]:
        gt, _ = fast_map_2f(m25, 18.0, 1100.0, y25, np.array([241.0]), np.array([27.0]), eps=0.0, n_panel=np_)
        v = float(gt['sigma_l'][0, 0])
        c2f_n.append(dict(n_panel=np_, sigma_l=v, rel_sl=abs(v-ref_sl)/abs(ref_sl)))
    for ep in [1.0, 0.1, 0.01, 0.001, 0.0]:
        gt, _ = fast_map_2f(m25, 18.0, 1100.0, y25, np.array([241.0]), np.array([27.0]), eps=ep, n_panel=64)
        v = float(gt['sigma_l'][0, 0])
        c2f_e.append(dict(eps=ep, sigma_l=v, rel_sl=abs(v-ref_sl)/abs(ref_sl)))
    out['convergence'] = dict(pqmv21_n_panel=c21_n, pqmv21_eps=c21_e, qmv2f_n_panel=c2f_n, qmv2f_eps=c2f_e)
    print("  2+1f n_panel rel_sl:", [(d['n_panel'], f"{d['rel_sl']:.2e}") for d in c21_n])
    print("  2+1f eps     rel_sl:", [(d['eps'], f"{d['rel_sl']:.2e}") for d in c21_e])
    print("  2f   n_panel rel_sl:", [(d['n_panel'], f"{d['rel_sl']:.2e}") for d in c2f_n])
    print("  2f   eps     rel_sl:", [(d['eps'], f"{d['rel_sl']:.2e}") for d in c2f_e])

    dst_j = os.path.join(HERE, 'final_spectra.json')
    dst_z = os.path.join(HERE, 'final_grids.npz')
    with open(dst_j, 'w') as f:
        json.dump(out, f, indent=2)
    np.savez_compressed(dst_z, **npz_data)
    print(f"\nDONE in {time.time()-t0:.1f} s -> {dst_j}, {dst_z}", flush=True)

if __name__ == '__main__':
    main()
