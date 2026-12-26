"""Exact real-time retarded spectral function analysis in 2+1f PQMV (5x5 CK-symmetric RPA).

Channels computed at each (omega, p):
  1. 'biorth_crit0': (1/pi) Im[ l_0^T G^R_Euc(omega, p) r_0 ]  (fixed p=0 soft mixed eigenmode, l_0^T r_0 = 1)
  2. 'biorth_critp': (1/pi) Im[ l_p^T G^R_Euc(omega, p) r_p ]  (pointwise static (0,p) soft mixed eigenmode)
  3. 'herm_crit0'  : (1/pi) Im[ u_0^T G^R_Mink(omega, p) u_0 / (u_0^T u_0) ] (positive-definite Minkowski projection!)
  4. 'sigma_l'     : (1/pi) Im[ G^R_Euc(omega, p)[0, 0] ]      (pure sigma_l-sigma_l in full mixed system)
  5. 'unmix_sl'    : (1/pi) Im[ 1 / Gamma^(2)_Euc(omega, p)[0, 0] ] (unmixed sigma_l)
  6. 'density_3x3' : (1/pi) Im[ (G^R_{3x3})[0, 0] ]            (sigma_l with density w0 mixing only)
  7. 'poly_4x4'    : (1/pi) Im[ (G^R_{4x4})[0, 0] ]            (sigma_l with Polyakov mixing only)
  8. 'nB_nB'       : (1/pi) Im[ G^R_{nB,nB}(omega, p) ]        (physical baryon-number correlator, 2612.26481 Eq. (37))
  9. 'unmix_pi'    : (1/pi) Im[ 1 / Gamma^(2)_pi(omega, p) ]   (unmixed pi^0 benchmark vs 2412.15949)
Also audits positivity of eigenvalues of -Im(Gamma^(2),R_Mink(omega, p))!
"""
import sys; import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pqmv_lib as pl
import polarization as pol

# Basis conversion Euclidean (hsl, hss, w0_E, A0^3_E, A0^8_E) -> Minkowski (hsl, hss, w0_M, A0^3_M, A0^8_M)
# ALL three temporal vector/gluon fields rotate as A_0^E = i A_0^M!
D_E2M = np.diag([1.0, 1.0, 1j, 1j, 1j])

def _soft_biorth_vec(M):
    """For complex-symmetric matrix M = M^T, find softest eigenmode (smallest Re(ev))
    and return (ev, r, l, u) with l = r normalized by r^T r = 1 (c-product) and
    unit Minkowski vector u = D_E2M^{-1} r / ||D_E2M^{-1} r||_2 (preserving all 5 components!).
    """
    M = 0.5 * (M + M.T)
    ev, V = np.linalg.eig(M)
    i = int(np.argmin(np.real(ev)))
    r = V[:, i].copy()
    cn = np.dot(r, r)
    if abs(cn) > 1e-10:
        r = r / np.sqrt(cn)
        l = r
    else:
        _, VL = np.linalg.eig(M.T)
        j = int(np.argmin(np.abs(np.linalg.eigvals(M.T) - ev[i])))
        l = VL[:, j]
        l = l / np.dot(l, r)
    u = np.linalg.inv(D_E2M) @ r
    u = u / max(np.linalg.norm(u), 1e-12)
    return ev[i], r, l, u

def compute_spectral_point(model, omega, p, T, muB, y, H0, r0, l0, u0,
                           gs=1.0, vac_scheme='vs_msbar', M_ren=650.0,
                           w0_kinetic=False, eps=0.0, n_panel=48, rp_lp_cache=None):
    hsl, hss, phi, phib, wi = y
    mu_eff = muB / 3.0 - model.h_w * wi
    hl = 0.5 * model.gm; hs = model.gm / np.sqrt(2.0)
    ml = hl * hsl; ms = hs * hss
    a3, a8i = pl.invert_poly_to_a(phi, phib, T)

    G2, _, _, _, _ = model.gamma2_matrix(omega, p, T, muB, y, gs=gs, vac_scheme=vac_scheme,
                                         M_ren=M_ren, w0_kinetic=w0_kinetic, eps=eps, n_panel=n_panel)
    # Pointwise static (0, p) eigenvector if not cached
    if rp_lp_cache is not None and p in rp_lp_cache:
        rp, lp = rp_lp_cache[p]
    else:
        G2_st, _, _, _, _ = model.gamma2_matrix(0.0, p, T, muB, y, gs=gs, vac_scheme=vac_scheme,
                                                M_ren=M_ren, w0_kinetic=w0_kinetic, eps=0.0, n_panel=n_panel)
        _, rp, lp, _ = _soft_biorth_vec(G2_st)
        if rp_lp_cache is not None:
            rp_lp_cache[p] = (rp, lp)

    G2 = 0.5 * (G2 + G2.T)
    G_E = np.linalg.inv(G2)
    G2_M = D_E2M @ G2 @ D_E2M
    G_M = np.linalg.inv(G2_M)
    # Audit positivity of the dynamical absorptive part -Im[D_E2M (G2 - H0) D_E2M] for omega > 0
    # (separating the static non-Hermitian CK entry H0[3,4] from dynamical dissipation!):
    dG2_M = D_E2M @ (G2 - H0) @ D_E2M
    min_neg_im = float(np.min(np.linalg.eigvalsh(-np.imag(dG2_M)))) if omega > 0 else 0.0

    # Nested subsystem G_00:
    g_3x3 = np.linalg.inv(G2[np.ix_([0,1,2],[0,1,2])])[0, 0]
    g_4x4 = np.linalg.inv(G2[np.ix_([0,1,3,4],[0,1,3,4])])[0, 0]
    g_unmix = 1.0 / G2[0, 0]
    g_pi = 1.0 / model.pion_gamma2(omega, p, T, muB, y, vac_scheme=vac_scheme, M_ren=M_ren, eps=eps, n_panel=n_panel)

    # Physical baryon-number retarded correlator G^R_{nB,nB} via 2612.26481 Eq. (37):
    bl = pol.bubbles_full_color_avg(omega, p, ml, model.ml0, T, mu_eff, a3, a8i,
                                    scheme=vac_scheme, M_ren=M_ren, eps=eps, n_panel=n_panel)
    bs = pol.bubbles_full_color_avg(omega, p, ms, model.ms0, T, mu_eff, a3, a8i,
                                    scheme=vac_scheme, M_ren=M_ren, eps=eps, n_panel=n_panel)
    chi0 = 2.0 * bl['00_1'] + bs['00_1']
    v_mu = np.array([
        2.0 * hl * bl['S0_1'],
        hs * bs['S0_1'],
        -1j * model.h_w * chi0,
        -1j * gs * (2.0 * bl['00_3'] + bs['00_3']),
        -1j * gs * (2.0 * bl['00_8'] + bs['00_8']),
    ], dtype=np.complex128)
    g_nB = (1.0 / 9.0) * (chi0 + v_mu @ (G_E @ v_mu))

    inv_pi = 1.0 / np.pi
    return dict(
        biorth_crit0 = float(inv_pi * np.imag(l0 @ (G_E @ r0))),
        biorth_critp = float(inv_pi * np.imag(lp @ (G_E @ rp))),
        herm_crit0   = float(inv_pi * np.imag(np.vdot(u0, G_M @ u0))),
        sigma_l      = float(inv_pi * np.imag(G_E[0, 0])),
        unmix_sl     = float(inv_pi * np.imag(g_unmix)),
        density_3x3  = float(inv_pi * np.imag(g_3x3)),
        poly_4x4     = float(inv_pi * np.imag(g_4x4)),
        nB_nB        = float(inv_pi * np.imag(g_nB)),
        unmix_pi     = float(inv_pi * np.imag(g_pi)),
        min_neg_im   = min_neg_im,
        re_G2_crit0  = float(np.real(l0 @ (G2 @ r0))),
        im_G2_crit0  = float(np.imag(l0 @ (G2 @ r0))),
        re_G2_sl     = float(np.real(G2[0, 0])),
        im_G2_sl     = float(np.imag(G2[0, 0])),
    )

def compute_spacelike_map(model, T, muB, y, ps, ws, gs=1.0, vac_scheme='vs_msbar',
                          M_ren=650.0, w0_kinetic=False, eps=0.0, n_panel=36):
    """Compute 2D spacelike grid (only 0 < omega < p; timelike filled with NaN or computed if requested)."""
    H0, _, _, _ = model.static_hessian_5x5(T, muB, y, gs=gs)
    ev0, r0, l0, u0 = _soft_biorth_vec(H0)
    keys = ['biorth_crit0', 'biorth_critp', 'herm_crit0', 'sigma_l', 'unmix_sl',
            'density_3x3', 'poly_4x4', 'nB_nB', 'unmix_pi', 'min_neg_im',
            're_G2_crit0', 'im_G2_crit0', 're_G2_sl', 'im_G2_sl']
    nw, np_ = len(ws), len(ps)
    grid = {k: np.full((nw, np_), np.nan) for k in keys}
    rp_lp_cache = {}
    for ip, p in enumerate(ps):
        if p < 1e-6:
            continue
        for iw, w in enumerate(ws):
            if w <= 0.0 or w >= p - 0.5:
                continue
            d = compute_spectral_point(model, w, p, T, muB, y, H0, r0, l0, u0,
                                       gs=gs, vac_scheme=vac_scheme, M_ren=M_ren,
                                       w0_kinetic=w0_kinetic, eps=eps, n_panel=n_panel,
                                       rp_lp_cache=rp_lp_cache)
            for k in keys:
                grid[k][iw, ip] = d[k]
    meta = dict(ev0_re=float(np.real(ev0)), ev0_im=float(np.imag(ev0)),
                r0_abs_norm=(np.abs(r0) / np.sum(np.abs(r0))).tolist(),
                u0_sq_norm=(np.abs(u0)**2).tolist(),
                H0_sl_sl=float(np.real(H0[0, 0])))
    return grid, meta

def find_peaks_1d(x, y):
    """Find local maxima of 1D array y(x) ignoring NaNs."""
    ok = np.isfinite(y)
    idx = np.where(ok)[0]
    if len(idx) < 3:
        return []
    xv = x[idx]; yv = y[idx]
    peaks = []
    for i in range(1, len(yv) - 1):
        if yv[i] > yv[i-1] and yv[i] > yv[i+1] and yv[i] > 0:
            # Quadratic refinement
            denom = yv[i-1] - 2*yv[i] + yv[i+1]
            dx = 0.5 * (yv[i-1] - yv[i+1]) / denom if abs(denom) > 1e-30 else 0.0
            dx = float(np.clip(dx, -0.5, 0.5))
            x_pk = xv[i] + dx * (xv[i+1] - xv[i]) if dx >= 0 else xv[i] + dx * (xv[i] - xv[i-1])
            y_pk = yv[i] - 0.125 * (yv[i-1] - yv[i+1])**2 / denom if abs(denom) > 1e-30 else yv[i]
            peaks.append((float(x_pk), float(y_pk), int(idx[i])))
    # Sort descending by height
    peaks.sort(key=lambda t: -t[1])
    return peaks

def analyze_double_peaks(grid, ps, ws, channel='biorth_crit0'):
    """Exhaustive peak finder in spacelike wedge 0 < omega < p:
      1. True 2D interior local maxima (strictly > all 8 valid neighbors)
      2. Fixed-p 1D slices rho(omega | p): detect any p with >= 2 distinct maxima in omega!
      3. Fixed-omega 1D slices rho(p | omega): detect any omega with >= 2 distinct maxima in p!
      4. Valley depth ratio between top 2 peaks!
    """
    A = grid[channel]
    nw, np_ = A.shape
    peaks_2d = []
    for iw in range(1, nw - 1):
        for ip in range(1, np_ - 1):
            val = A[iw, ip]
            if not np.isfinite(val) or val <= 0:
                continue
            nbrs = A[iw-1:iw+2, ip-1:ip+2]
            mask = np.ones((3, 3), dtype=bool); mask[1, 1] = False
            nv = nbrs[mask]
            # Only interior points where all 8 neighbors exist (or at least 6 valid)
            if np.sum(np.isfinite(nv)) >= 6 and np.all(val > nv[np.isfinite(nv)]):
                peaks_2d.append(dict(omega=float(ws[iw]), p=float(ps[ip]), height=float(val), iw=iw, ip=ip))
    peaks_2d.sort(key=lambda d: -d['height'])

    # Fixed-p slices with >= 2 peaks
    multi_p = []
    for ip, p in enumerate(ps):
        pks = find_peaks_1d(ws, A[:, ip])
        if len(pks) >= 2:
            i1, i2 = sorted([pks[0][2], pks[1][2]])
            valley = float(np.nanmin(A[i1:i2+1, ip]))
            h_min = min(pks[0][1], pks[1][1])
            prom = (h_min - valley) / max(h_min, 1e-30)
            multi_p.append(dict(p=float(p), w1=pks[0][0], h1=pks[0][1],
                                w2=pks[1][0], h2=pks[1][1], valley=valley, rel_dip=float(prom)))

    # Fixed-omega slices with >= 2 peaks
    multi_w = []
    for iw, w in enumerate(ws):
        pks = find_peaks_1d(ps, A[iw, :])
        if len(pks) >= 2:
            i1, i2 = sorted([pks[0][2], pks[1][2]])
            valley = float(np.nanmin(A[iw, i1:i2+1]))
            h_min = min(pks[0][1], pks[1][1])
            prom = (h_min - valley) / max(h_min, 1e-30)
            multi_w.append(dict(omega=float(w), p1=pks[0][0], h1=pks[0][1],
                                p2=pks[1][0], h2=pks[1][1], valley=valley, rel_dip=float(prom)))

    # Global max in spacelike region
    if np.any(np.isfinite(A)):
        idx_max = np.unravel_index(np.nanargmax(A), A.shape)
        gmax = dict(omega=float(ws[idx_max[0]]), p=float(ps[idx_max[1]]), height=float(A[idx_max]))
    else:
        gmax = None
    return dict(global_max=gmax, peaks_2d=peaks_2d[:5],
                n_multi_p=len(multi_p), best_multi_p=max(multi_p, key=lambda d: d['rel_dip']) if multi_p else None,
                n_multi_w=len(multi_w), best_multi_w=max(multi_w, key=lambda d: d['rel_dip']) if multi_w else None)

if __name__ == '__main__':
    print("spectral_analysis.py module ready.")
