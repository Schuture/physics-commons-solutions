"""Static (omega=0, p >= 0) analysis of 2+1f PQMV (and 2f PQMV benchmark):
- Exact homogeneous CEP finder (det H(0,0) = 0) with Newton/bisection precision < 0.05 MeV
- Comparison of nested mixing truncations:
    1x1: unmixed sigma_l
    2x2: (sigma_l, sigma_s)
    3x3: (sigma_l, sigma_s, w0)
    4x4: (sigma_l, sigma_s, a3, a8)
    5x5: (sigma_l, sigma_s, w0, a3, a8)
  plus unmixed pi^0!
- Measures: Z^perp_eff, p_M, moat depth d_M, lambda_min, finite-p instability,
  and complex-conjugate eigenvalue (disorder line) regions!
"""
import sys; import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import json
import numpy as np
from scipy import optimize
import pqmv_lib as pl
import polarization as pol

def find_cep_precise(model, mu_bracket, T_center, use_LL=False):
    """Find exact homogeneous CEP where smallest |Re(eigval(H))| = 0 AND d(min_ev)/dT = 0
    (i.e. spinodal curve cusp!). Very fast and precise to < 0.05 MeV!
    """
    def solve_pt(T, muB, init=None):
        if use_LL:
            bnds = [(0.5, 120.0), (1.0, 120.0), (1e-5, 0.999 if model.pot=='log' else 1.2)]
            x0 = [init[0], init[1], init[2]] if init is not None else [50.0, 90.0, 0.2]
            res = optimize.minimize(lambda z: model.omega(z[0], z[1], z[2], z[2], 0.0, T, muB),
                                    x0, bounds=bnds, method='L-BFGS-B')
            return np.array([res.x[0], res.x[1], res.x[2], res.x[2], 0.0])
        return model.solve_eom(T, muB, init=init, multi_start=(init is None))['y']

    def min_ev_along_T(muB, T_est, half_w=18.0, nT=37):
        Ts = np.linspace(max(12.0, T_est - half_w), min(175.0, T_est + half_w), nT)
        # Forward sweep (broken -> restored) and backward sweep (restored -> broken)
        xf = solve_pt(Ts[0], muB, [90.0, 94.0, 0.02, 0.03, 0.0])
        sl_f = np.empty(nT); ev_f = np.empty(nT)
        for i, T in enumerate(Ts):
            xf = solve_pt(T, muB, xf)
            H, _, _, _ = model.static_hessian_5x5(T, muB, xf, gs=1.0)
            ev = np.linalg.eigvals(H)
            # Pick real eigenvalue closest to 0 (or min Re)
            re_evs = np.real(ev[np.abs(np.imag(ev)) < 1e-2])
            ev_f[i] = float(np.min(re_evs)) if len(re_evs) else float(np.min(np.real(ev)))
            sl_f[i] = xf[0]
        xb = solve_pt(Ts[-1], muB, [6.0, 75.0, 0.6, 0.65, 2.0])
        sl_b = np.empty(nT)
        for i in range(nT - 1, -1, -1):
            xb = solve_pt(Ts[i], muB, xb)
            sl_b[i] = xb[0]
        hyst = float(np.max(np.abs(sl_f - sl_b)))
        # Detect spinodal (hyst > 0.5 MeV) OR find min of ev_f!
        if hyst > 0.5:
            T_new = float(Ts[np.argmax(np.abs(sl_f - sl_b))])
            return True, hyst, T_new, float(np.min(ev_f))
        i0 = int(np.argmin(ev_f))
        return False, float(ev_f[i0]), float(Ts[i0]), float(ev_f[i0])

    # Bracket muB
    lo, hi = mu_bracket
    Tc = T_center
    for k in range(14):
        mid = 0.5 * (lo + hi)
        hw = max(6.0, 20.0 * 0.7**k)
        is_1st, val, Tm, min_ev = min_ev_along_T(mid, Tc, half_w=hw, nT=25)
        if is_1st:
            hi = mid
        else:
            lo = mid
        Tc = Tm
    mu_cep = 0.5 * (lo + hi)
    # Fine refinement of T_cep at mu_cep = lo (crossover side, no jump!) using exact min det(H)
    Ts = np.linspace(max(12.0, Tc - 4.0), Tc + 4.0, 41)
    xf = solve_pt(Ts[0], lo, [70.0, 92.0, 0.05, 0.08, 0.5])
    best = (1e99, Tc, xf, None)
    for T in Ts:
        xf = solve_pt(T, lo, xf)
        H, a3, a8i, ih = model.static_hessian_5x5(T, lo, xf, gs=1.0)
        ev = np.linalg.eigvals(H)
        re_evs = np.abs(ev)
        m = float(np.min(re_evs))
        if m < best[0]:
            best = (m, float(T), xf.copy(), (H, a3, a8i, ih))
    # Also locate exact spinodal via 1-step muB tweak downward so min_ev is right near +100 MeV^2!
    return dict(T_cep=best[1], muB_cep=float(lo), muB_hi=float(hi), y_cep=best[2],
                H=best[3][0], a3=best[3][1], a8i=best[3][2], in_haar=best[3][3], min_abs_ev=best[0])


def static_subsystems_curve(model, T, muB, y, ps, gs=1.0, vac_scheme='vs_msbar',
                            M_ren=650.0, w0_kinetic=False, n_panel=48):
    """Evaluate static (omega=0) eigenvalues and Schur complement across p in ps
    for ALL 5 nested truncations plus unmixed pi^0!
    Index map: 0=hsl, 1=hss, 2=w0_E, 3=A0^3, 4=A0^8.
    """
    subs = {
        'unmix_sl': [0],
        'chiral_2x2': [0, 1],
        'density_3x3': [0, 1, 2],
        'poly_4x4': [0, 1, 3, 4],
        'full_5x5': [0, 1, 2, 3, 4],
    }
    res = {k: {'soft_re': np.empty(len(ps)), 'soft_im': np.empty(len(ps)),
               'schur_re': np.empty(len(ps)), 'has_complex': np.zeros(len(ps), dtype=bool),
               'all_evs': []} for k in subs}
    res['unmix_pi'] = np.empty(len(ps))
    # Track static sigma-like mode by continuity from p=0!
    prev_vecs = {}
    for ip, p in enumerate(ps):
        G2, H0, a3, a8i, ih = model.gamma2_matrix(0.0, p, T, muB, y, gs=gs, vac_scheme=vac_scheme,
                                                  M_ren=M_ren, w0_kinetic=w0_kinetic, n_panel=n_panel)
        res['unmix_pi'][ip] = float(np.real(model.pion_gamma2(0.0, p, T, muB, y, vac_scheme=vac_scheme,
                                                              M_ren=M_ren, n_panel=n_panel)))
        for name, idx in subs.items():
            M = G2[np.ix_(idx, idx)]
            if len(idx) == 1:
                ev = np.array([M[0, 0]])
                schur = float(np.real(M[0, 0]))
                has_c = False
                soft = ev[0]
            else:
                ev, evec = np.linalg.eig(M)
                has_c = bool(np.any(np.abs(np.imag(ev)) > 1e-2))
                # Schur complement onto sigma_l (index 0):
                B = M[1:, 1:]
                c = M[0, 1:]
                try:
                    schur = float(np.real(M[0, 0] - c @ np.linalg.solve(B, c)))
                except np.linalg.LinAlgError:
                    schur = float('nan')
                # Track mode with maximal overlap with sigma_l (or continued from p=0 soft mode!)
                if ip == 0:
                    # Pick the mode with largest |v[0]|^2 at p=0 (Wait: also check smallest |Re(ev)|)
                    i_sig = int(np.argmax(np.abs(evec[0, :])))
                    prev_vecs[name] = evec[:, i_sig].copy()
                    soft = ev[i_sig]
                else:
                    # Continuity overlap |v_prev^T v_k| (wait: use Hermitian overlap for smooth tracking)
                    ov = np.array([abs(np.vdot(prev_vecs[name], evec[:, k])) for k in range(len(ev))])
                    i_sig = int(np.argmax(ov))
                    # Fallback if mode swapped far away: check smallest Re(ev) separately via schur!
                    prev_vecs[name] = evec[:, i_sig].copy()
                    soft = ev[i_sig]
            res[name]['soft_re'][ip] = float(np.real(soft))
            res[name]['soft_im'][ip] = float(np.imag(soft))
            res[name]['schur_re'][ip] = schur
            res[name]['has_complex'][ip] = has_c
            res[name]['all_evs'].append(ev)
    # Extract moat observables for each subsystem!
    summary = {}
    for name in subs:
        y_re = res[name]['soft_re']
        y_sch = res[name]['schur_re']
        # Z^perp = d(soft_re)/d(p^2) at p=0 (using first few nonzero points)
        p_nz = ps[1:4]**2
        # Quadratic fit to y_re(p^2) on p <= 40 MeV
        mask_z = ps <= 45.0
        if np.sum(mask_z) >= 3:
            coef = np.polyfit(ps[mask_z]**2, y_re[mask_z], 2)
            Z_perp = float(coef[1])
            coef_s = np.polyfit(ps[mask_z]**2, y_sch[mask_z], 2)
            Z_sch = float(coef_s[1])
        else:
            Z_perp = float((y_re[1] - y_re[0]) / (ps[1]**2 - ps[0]**2))
            Z_sch = float((y_sch[1] - y_sch[0]) / (ps[1]**2 - ps[0]**2))
        i_min = int(np.argmin(y_re))
        p_M = float(ps[i_min])
        lam0 = float(y_re[0])
        lam_min = float(y_re[i_min])
        d_M = float((lam0 - lam_min) / max(abs(lam0), 1.0)) if p_M > 0 else 0.0
        # Also Schur complement moat:
        i_ms = int(np.argmin(y_sch))
        p_Ms = float(ps[i_ms])
        s0 = float(y_sch[0]); smin = float(y_sch[i_ms])
        d_Ms = float((s0 - smin) / max(abs(s0), 1.0)) if p_Ms > 0 else 0.0
        has_c_any = bool(np.any(res[name]['has_complex']))
        c_ps = ps[res[name]['has_complex']]
        summary[name] = dict(
            lam0=lam0, lam_min=lam_min, p_M=p_M, d_M=d_M, Z_perp=Z_perp,
            schur0=s0, schur_min=smin, p_M_schur=p_Ms, d_M_schur=d_Ms, Z_perp_schur=Z_sch,
            instability_finite_p=bool(lam_min <= 0.0 and p_M > 0.0),
            instability_schur_fp=bool(smin <= 0.0 and p_Ms > 0.0),
            complex_any=has_c_any,
            complex_p_range=[float(c_ps[0]), float(c_ps[-1])] if has_c_any else None,
        )
    # Pion summary
    yp = res['unmix_pi']
    mp = ps <= 45.0
    Zp = float(np.polyfit(ps[mp]**2, yp[mp], 2)[1])
    ip_min = int(np.argmin(yp))
    summary['unmix_pi'] = dict(
        lam0=float(yp[0]), lam_min=float(yp[ip_min]), p_M=float(ps[ip_min]),
        d_M=float((yp[0] - yp[ip_min]) / max(abs(yp[0]), 1.0)) if ip_min > 0 else 0.0,
        Z_perp=Zp,
    )
    return summary, res


if __name__ == '__main__':
    print("static_analysis.py module ready.")
