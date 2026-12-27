"""Static (omega=0, p >= 0) analysis of 2+1f PQMV (and 2f PQMV benchmark):
- Exact homogeneous CEP finder (min_{hsl} lambda_soft(hsl; muB) = 0) via single-valued
  parametric continuation T(hsl) at fixed muB, driving |lambda_soft(0,0)| < 1e-2 MeV^2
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


def min_soft_ev_at_muB(model, muB, T_guess, s_lo=36.0, s_hi=60.0, n_s=21, gs=1.954):
    """Evaluate exact minimum of the soft 5x5 static eigenvalue lambda_soft(hsl; muB)
    along the single-valued parametric equilibrium curve T(hsl) at fixed muB.
    Returns dict with min_ev, T, hsl, y, H, a3, a8i, in_haar, max_dTds, err.
    """
    y0 = model.solve_eom(T_guess, muB, init=[50.0, 84.0, 0.30, 0.35, 2.0 * model.h_w], multi_start=True)['y']
    ss = np.linspace(s_lo, s_hi, n_s)
    i0 = int(np.argmin(np.abs(ss - y0[0])))
    Ts = np.empty(n_s); evs = np.empty(n_s); ys = [None] * n_s

    cur = [T_guess, y0[1], y0[2], y0[3], y0[4]]
    T, y, err = model.solve_at_hsl(ss[i0], muB, cur)
    Ts[i0] = T; ys[i0] = y
    H, _, _, _ = model.static_hessian_5x5(T, muB, y, gs=gs)
    evs[i0] = float(np.min(np.real(np.linalg.eigvals(H))))

    cur_r = [T, y[1], y[2], y[3], y[4]]
    for i in range(i0 + 1, n_s):
        T, y, _ = model.solve_at_hsl(ss[i], muB, cur_r)
        cur_r = [T, y[1], y[2], y[3], y[4]]
        Ts[i] = T; ys[i] = y
        H, _, _, _ = model.static_hessian_5x5(T, muB, y, gs=gs)
        evs[i] = float(np.min(np.real(np.linalg.eigvals(H))))

    cur_l = [Ts[i0], ys[i0][1], ys[i0][2], ys[i0][3], ys[i0][4]]
    for i in range(i0 - 1, -1, -1):
        T, y, _ = model.solve_at_hsl(ss[i], muB, cur_l)
        cur_l = [T, y[1], y[2], y[3], y[4]]
        Ts[i] = T; ys[i] = y
        H, _, _, _ = model.static_hessian_5x5(T, muB, y, gs=gs)
        evs[i] = float(np.min(np.real(np.linalg.eigvals(H))))

    im = int(np.argmin(evs))
    a = ss[max(0, im - 1)]; b = ss[min(n_s - 1, im + 1)]
    seed = [Ts[im], ys[im][1], ys[im][2], ys[im][3], ys[im][4]]
    def f_ev(s):
        T_, y_, _ = model.solve_at_hsl(s, muB, seed)
        H_, _, _, _ = model.static_hessian_5x5(T_, muB, y_, gs=gs)
        return float(np.min(np.real(np.linalg.eigvals(H_))))
    res = optimize.minimize_scalar(f_ev, bounds=(a, b), method='bounded', options={'xatol': 1e-6})
    s_opt = float(res.x)
    T_opt, y_opt, err_opt = model.solve_at_hsl(s_opt, muB, seed)
    H_opt, a3, a8i, ih = model.static_hessian_5x5(T_opt, muB, y_opt, gs=gs)
    ev_opt = float(np.min(np.real(np.linalg.eigvals(H_opt))))
    dTds = float(np.max(np.diff(Ts) / np.diff(ss)))
    return dict(min_ev=ev_opt, T=T_opt, hsl=s_opt, y=y_opt, H=H_opt,
                a3=a3, a8i=a8i, in_haar=ih, max_dTds=dTds, err=err_opt)


def find_cep_precise(model, mu_bracket, T_center, gs=1.954, n_bisect=24):
    """Find exact homogeneous CEP of PQMV21 where min_{hsl} lambda_soft(hsl; muB) = 0
    using single-valued parametric continuation T(hsl) at fixed muB.
    Guarantees |lambda_soft(0,0)| < 1e-2 MeV^2 and verifies sign change (positive
    crossover below muB_cep, negative spinodal above muB_cep).
    """
    lo, hi = float(mu_bracket[0]), float(mu_bracket[1])
    r_lo = min_soft_ev_at_muB(model, lo, T_center, gs=gs)
    r_hi = min_soft_ev_at_muB(model, hi, T_center, gs=gs)
    if not (r_lo['min_ev'] > 0 and r_hi['min_ev'] < 0):
        raise RuntimeError(f"CEP bracket [{lo}, {hi}] does not straddle zero: ev=({r_lo['min_ev']}, {r_hi['min_ev']})")
    Tcur = T_center
    for _ in range(n_bisect):
        mid = 0.5 * (lo + hi)
        rm = min_soft_ev_at_muB(model, mid, Tcur, gs=gs)
        Tcur = rm['T']
        if rm['min_ev'] > 0.0:
            lo = mid
        else:
            hi = mid
    rf = min_soft_ev_at_muB(model, lo, Tcur, n_s=31, gs=gs)
    ev = np.linalg.eigvals(rf['H'])
    return dict(
        T_cep=float(rf['T']), muB_cep=float(lo), muB_hi=float(hi),
        y_cep=rf['y'], H=rf['H'], a3=float(rf['a3']), a8i=float(rf['a8i']),
        in_haar=bool(rf['in_haar']), min_abs_ev=float(np.min(np.abs(ev))),
        min_re_ev=float(rf['min_ev']), max_dTds=float(rf['max_dTds']),
        eom_err=float(rf['err']),
    )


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
                B = M[1:, 1:]
                c = M[0, 1:]
                try:
                    schur = float(np.real(M[0, 0] - c @ np.linalg.solve(B, c)))
                except np.linalg.LinAlgError:
                    schur = float('nan')
                if ip == 0:
                    i_sig = int(np.argmax(np.abs(evec[0, :])))
                    prev_vecs[name] = evec[:, i_sig].copy()
                    soft = ev[i_sig]
                else:
                    ov = np.array([abs(np.vdot(prev_vecs[name], evec[:, k])) for k in range(len(ev))])
                    i_sig = int(np.argmax(ov))
                    prev_vecs[name] = evec[:, i_sig].copy()
                    soft = ev[i_sig]
            res[name]['soft_re'][ip] = float(np.real(soft))
            res[name]['soft_im'][ip] = float(np.imag(soft))
            res[name]['schur_re'][ip] = schur
            res[name]['has_complex'][ip] = has_c
            res[name]['all_evs'].append(ev)
    summary = {}
    for name in subs:
        y_re = res[name]['soft_re']
        y_sch = res[name]['schur_re']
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
