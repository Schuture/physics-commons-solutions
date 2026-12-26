"""Comprehensive real-time spacelike (0 < omega < |p|) spectral function computation
for PC-003743 across all key physical regimes:
  A. 2+1f PQMV (Cao 2504.18874 params, pot='log', T0_mode='sww', gm=5.756):
     - h_w = 0.0, 1.0, 2.0 at dT = 0.5, 5.0, 20.0 MeV above homogeneous CEP (5x5 mixing)
     - Deep moat regime: (T=60, muB=1000 MeV), h_w = 0.0 and 1.0 (5x5 mixing)
  B. 2f QMV (Rennecke-Yin 2510.06712 + HRS 2308.16244, h=7.5, m_sig=480 MeV):
     - Moat-at-CEP / mixing-induced moat regime (h_w = 1.8, 2.5 near CEP / Lifshitz point!)
     - Exact h_w = 0.0 unmixed baseline vs h_w = 1.8, 2.5 mixed!
  C. 2f PQMV with Polyakov loop + h=7.5 (moat-at-CEP WITH Polyakov mixing!)
  D. Timelike check (omega > |p|) + positivity audit + cutoff/renormalization robustness!
  E. Convergence table (n_panel, eps, grid spacing, Lambda_cut) running one size beyond!
"""
import sys; import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import warnings; warnings.filterwarnings('ignore')
import json, time
import numpy as np
import pqmv_lib as pl
import polarization as pol
import spectral_analysis as sa
import check_ry_moat_cep as crm

pl.K_GRID, pl.MEAS = pl.make_k_quad(300.0, 96)

def compute_2f_point_map(m2f, T, muB, y, ps, ws, gs=1.954, vac_scheme='vs_msbar_o4',
                         M_ren=650.0, w0_kinetic=False, eps=0.0, n_panel=32):
    """Compute exact 2D spacelike map for PQMV2f (2x2 or 4x4) with all channels."""
    n = 4 if m2f.use_poly else 2
    D_E2M = np.diag([1.0, 1j, 1j, 1j][:n])
    _, H0 = m2f.gamma2_4x4(0.0, 0.0, T, muB, y, gs=gs, vac_scheme=vac_scheme,
                           M_ren=M_ren, w0_kinetic=w0_kinetic, eps=0.0, n_panel=n_panel)
    H0s = 0.5 * (H0 + H0.T)
    ev0, V0 = np.linalg.eig(H0s)
    i0 = int(np.argmax(np.abs(V0[0, :]))) # sigma-dominated (and critical) mode!
    i_soft = int(np.argmin(np.real(ev0)))
    r0 = V0[:, i0].copy()
    cn = np.dot(r0, r0)
    r0 = r0 / np.sqrt(cn) if abs(cn) > 1e-10 else r0
    l0 = r0
    u0 = np.linalg.inv(D_E2M) @ r0; u0 = u0 / max(np.linalg.norm(u0), 1e-12)

    keys = ['biorth_crit0', 'biorth_critp', 'herm_crit0', 'sigma_l', 'unmix_sl',
            'nB_nB', 'min_neg_im', 're_G2_sl', 'im_G2_sl']
    nw, np_ = len(ws), len(ps)
    grid = {k: np.full((nw, np_), np.nan) for k in keys}
    s, phi, phib, wi = y
    mu_eff = muB / 3.0 - m2f.h_w * wi
    hs = 0.5 * m2f.h; mq = hs * s
    a3, a8i = pl.invert_poly_to_a(phi, phib, T) if m2f.use_poly else (0.0, 0.0)

    rp_cache = {}
    for ip, p in enumerate(ps):
        if p < 1e-6: continue
        G2_st, _ = m2f.gamma2_4x4(0.0, p, T, muB, y, gs=gs, vac_scheme=vac_scheme,
                                  M_ren=M_ren, w0_kinetic=w0_kinetic, eps=0.0, n_panel=n_panel)
        G2_st = 0.5 * (G2_st + G2_st.T)
        evp, Vp = np.linalg.eig(G2_st)
        ip_ = int(np.argmax([abs(np.vdot(r0, Vp[:, k])) for k in range(n)]))
        rp = Vp[:, ip_].copy()
        cnp = np.dot(rp, rp)
        rp = rp / np.sqrt(cnp) if abs(cnp) > 1e-10 else rp
        lp = rp
        for iw, w in enumerate(ws):
            if w <= 0.0 or w >= p - 0.5: continue
            G2, _ = m2f.gamma2_4x4(w, p, T, muB, y, gs=gs, vac_scheme=vac_scheme,
                                   M_ren=M_ren, w0_kinetic=w0_kinetic, eps=eps, n_panel=n_panel)
            G2 = 0.5 * (G2 + G2.T)
            G_E = np.linalg.inv(G2)
            G2_M = D_E2M @ G2 @ D_E2M
            G_M = np.linalg.inv(G2_M)
            min_nim = float(np.min(np.linalg.eigvalsh(-np.imag(D_E2M @ (G2 - H0s) @ D_E2M))))
            # nB_nB via 2612.26481 Eq. (37)
            bl = pol.bubbles_full_color_avg(w, p, mq, m2f.mq0, T, mu_eff, a3, a8i,
                                            scheme=vac_scheme, M_ren=M_ren, eps=eps, n_panel=n_panel)
            chi0 = 2.0 * bl['00_1']
            v_mu = np.array([2.0*hs*bl['S0_1'], -1j*m2f.h_w*chi0] +
                            ([-1j*gs*2.0*bl['00_3'], -1j*gs*2.0*bl['00_8']] if m2f.use_poly else []),
                            dtype=np.complex128)
            g_nB = (1.0 / 9.0) * (chi0 + v_mu @ (G_E @ v_mu))
            ip_pi = 1.0 / np.pi
            grid['biorth_crit0'][iw, ip] = float(ip_pi * np.imag(l0 @ (G_E @ r0)))
            grid['biorth_critp'][iw, ip] = float(ip_pi * np.imag(lp @ (G_E @ rp)))
            grid['herm_crit0'][iw, ip]   = float(ip_pi * np.imag(np.vdot(u0, G_M @ u0)))
            grid['sigma_l'][iw, ip]      = float(ip_pi * np.imag(G_E[0, 0]))
            grid['unmix_sl'][iw, ip]     = float(ip_pi * np.imag(1.0 / G2[0, 0]))
            grid['nB_nB'][iw, ip]        = float(ip_pi * np.imag(g_nB))
            grid['min_neg_im'][iw, ip]   = min_nim
            grid['re_G2_sl'][iw, ip]     = float(np.real(G2[0, 0]))
            grid['im_G2_sl'][iw, ip]     = float(np.imag(G2[0, 0]))
    meta = dict(ev_sig=float(np.real(ev0[i0])), ev_soft=float(np.real(ev0[i_soft])),
                H0_sl=float(np.real(H0[0, 0])),
                r0_abs_norm=(np.abs(r0)/np.sum(np.abs(r0))).tolist(),
                u0_sq_norm=(np.abs(u0)**2).tolist())
    return grid, meta

def summarize_map(label, grid, meta, ps, ws, channels):
    min_nim = float(np.nanmin(grid['min_neg_im']))
    print(f"\n[{label}] ev0={meta['ev_sig'] if 'ev_sig' in meta else meta['ev0_re']:.0f}, "
          f"H0_sl={meta.get('H0_sl', meta.get('H0_sl_sl', 0)):.0f}, "
          f"|r0|={np.round(meta['r0_abs_norm'], 3)}, min_eig(-Im G2_M)={min_nim:.3e}", flush=True)
    out = {'meta': meta, 'min_neg_im_G2M': min_nim, 'channels': {}}
    for ch in channels:
        pk = sa.analyze_double_peaks(grid, ps, ws, channel=ch)
        out['channels'][ch] = pk
        gm = pk['global_max']
        bp = pk['best_multi_p']
        bw = pk['best_multi_w']
        p2 = pk['peaks_2d']
        s_p2 = [(round(d['omega'],1), round(d['p'],1), round(d['height'],6)) for d in p2[:3]]
        s_bp = f"p={bp['p']:.0f}: w1={bp['w1']:.1f}({bp['h1']:.2e}), w2={bp['w2']:.1f}({bp['h2']:.2e}), dip={bp['rel_dip']:.3f}" if bp else "none"
        s_bw = f"w={bw['omega']:.1f}: p1={bw['p1']:.0f}({bw['h1']:.2e}), p2={bw['p2']:.0f}({bw['h2']:.2e}), dip={bw['rel_dip']:.3f}" if bw else "none"
        print(f"  {ch:13s}: gmax=({gm['omega']:5.1f},{gm['p']:5.1f},{gm['height']:.2e}) | 2D_pks={len(p2)} {s_p2[:2]} | 2pk_fix_p=[{s_bp}] | 2pk_fix_w=[{s_bw}]", flush=True)
    return out

if __name__ == '__main__':
    print("run_spectral.py loaded — import or run via main driver.")
