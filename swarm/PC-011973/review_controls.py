"""Small historical controls for the review; never used for production.

The ACF quadrature and simplex below reproduce the submitted prescription
at the originally tested LISA mass. Rerun with a tighter simplex tolerance
to isolate optimization error from the effect of changing time samples.
"""
import os, json, math
import numpy as np
from scipy.linalg import solve_triangular
from scipy.optimize import minimize
import analyze_measurability as am
from analyze_measurability import qnm_220_kerr, CAP_DEFAULT
from tail_fit import tail
from spectroscopy import biases


def compute_acf_toeplitz(det, t_grid, f_low=None, f_high=None, n_log=6000, n_lin=6000,
                         cap_fac=CAP_DEFAULT, include_confusion=True):
    dt = float(t_grid[1] - t_grid[0])
    N = len(t_grid)
    taus = np.arange(N) * dt
    T_max = max(taus[-1], dt)
    f_nyq = 0.5 / dt
    fl = det.f_low_default if f_low is None else f_low
    fh = f_nyq if f_high is None else min(f_high, f_nyq)
    f_ref = 1e-2 if det.is_lisa else 100.0
    s_bkt = float(det.psd(f_ref, include_confusion=include_confusion))
    s_cap = cap_fac * s_bkt

    acf = np.zeros(N, dtype=float)
    if fl > 0.0:
        n0 = max(250, min(8000, int(math.ceil(20.0 * fl * T_max))))
        f0 = np.linspace(0.0, fl, n0)
        w0 = np.full(n0, f0[1] - f0[0]); w0[0] *= 0.5; w0[-1] *= 0.5
        for j0 in range(0, N, 64):
            j1 = min(N, j0 + 64)
            acf[j0:j1] += (np.cos(2.0 * math.pi * np.outer(taus[j0:j1], f0)) @ w0) * s_cap

    f_split = min(fh * 0.5, max(fl * 20.0, 2e-3 if det.is_lisa else 30.0))
    if f_split > fl:
        f1 = np.geomspace(fl, f_split, n_log)
        s1 = np.minimum(det.psd(f1, include_confusion=include_confusion), s_cap)
        w1 = np.zeros_like(f1)
        w1[0] = 0.5 * (f1[1] - f1[0]); w1[-1] = 0.5 * (f1[-1] - f1[-2])
        w1[1:-1] = 0.5 * (f1[2:] - f1[:-2])
        sw1 = s1 * w1
        for j0 in range(0, N, 64):
            j1 = min(N, j0 + 64)
            acf[j0:j1] += np.cos(2.0 * math.pi * np.outer(taus[j0:j1], f1)) @ sw1

    df_target = 1.0 / (8.0 * T_max)
    n_use = max(n_lin, min(160000, int(math.ceil((fh - f_split) / df_target))))
    if fh > f_split:
        f2 = np.linspace(f_split, fh, n_use)
        s2 = np.minimum(det.psd(f2, include_confusion=include_confusion), s_cap)
        df2 = f2[1] - f2[0]
        w2 = np.full(n_use, df2); w2[0] *= 0.5; w2[-1] *= 0.5
        sw2 = s2 * w2
        for j0 in range(0, N, 64):
            j1 = min(N, j0 + 64)
            acf[j0:j1] += np.cos(2.0 * math.pi * np.outer(taus[j0:j1], f2)) @ sw2

    idx = np.abs(np.arange(N)[:, None] - np.arange(N)[None, :])
    C = acf[idx] / (det.network_snr_factor ** 2)
    return C


class OriginalLike:
    def __init__(self,C):
        self.W = solve_triangular(np.linalg.cholesky(C),np.eye(len(C)),lower=True)
    def whiten(self,x):
        return self.W@x
    def gram(self,X):
        w = self.W@X
        return w.T@w


def bias_calc(tdl, ts_M, h_re, h_im, Aq_t0, pq_t0, is_lisa=False, is_real=False, t0=15.0, tol=1e-5):
    dt = ts_M - t0

    def mw(p):
        Ms, chi, aq, pq = p
        om, gm = qnm_220_kerr(chi); om /= Ms; gm /= Ms
        if is_real:
            return tdl.whiten(aq * np.exp(-gm * dt) * np.cos(om * dt + pq))
        hc = aq * np.exp(-gm * dt - 1j * (om * dt + pq))
        return np.concatenate([tdl.whiten(hc.real), tdl.whiten(hc.imag)]) if (is_lisa and h_im is not None) else tdl.whiten(hc.real)

    wd = np.concatenate([tdl.whiten(h_re), tdl.whiten(h_im)]) if (is_lisa and h_im is not None) else tdl.whiten(h_re)
    p0 = np.array([1.0, 0.0, Aq_t0, pq_t0], dtype=float)
    st = [1e-5, 1e-5, max(1e-35, 1e-5 * Aq_t0), 1e-5]
    J = np.column_stack([(mw(p0 + np.eye(4)[k] * st[k]) - mw(p0 - np.eye(4)[k] * st[k])) / (2.0 * st[k]) for k in range(4)])
    F = J.T @ J; ds = np.sqrt(np.maximum(1e-30, np.diag(F)))
    cov = np.linalg.inv(F / np.outer(ds, ds)) / np.outer(ds, ds)
    sig = np.sqrt(np.maximum(0.0, np.diag(cov)))
    dth = cov @ (J.T @ (wd - mw(p0)))
    sol = minimize(lambda p: 0.5 * float(np.sum((wd - mw(p)) ** 2)) if (0.5 <= p[0] <= 2.0 and abs(p[1]) <= 0.9 and p[2] >= 0) else 1e30,
                   p0, method="Nelder-Mead", options={"maxiter": 450, "xatol": tol})
    dth_m = sol.x - p0
    rho_pm = float(np.linalg.norm(wd))
    max_b = max(abs(dth_m[0]) / sig[0], abs(dth_m[1]) / sig[1])
    return dict(crit_simplex=float(rho_pm/max_b),
                crit_linear=float(rho_pm/max(abs(dth[0])/sig[0],abs(dth[1])/sig[1])),
                n_iter=int(sol.nit), converged=bool(sol.success), loss=float(sol.fun))


def historical_distances(dets,params):
    """Replay the remaining published detector configurations at fixed mass."""
    runs = {}
    for name,M in [('ET-D-tri',20),('CE-40km',20),('CE-40km-LF',20),
                   ('LISA',150000),('LISA',450000)]:
        det = dets[name]
        rows = {}
        for key in ('capture_n1','ecc_e0.95','ecc_e0.9'):
            tp = params[key]
            t = np.linspace(tp['t_cross'],850.,180)
            W = OriginalLike(compute_acf_toeplitz(det,t*M*am.M_SEC))
            h = am.strain_scale(M,1.)*tail(t,tp)
            rho = np.linalg.norm(W.whiten(h))
            projection = 1. if det.is_lisa else abs(math.cos(tp['phi_t']))
            if name.endswith('-tri'):
                projection *= 1.5/am.ET_LINEAR
            rows[key] = dict(M_det=M,posted_model=rho*projection/5.,full_envelope=rho/5.)
        runs[name+'_'+str(M)] = rows
    return runs


def control():
    with open(os.path.join(am.HERE,'data','posted_controls.json')) as file:
        old = json.load(file)
    params = old['clean_tail_params']
    d = am.make_detectors()
    out = {'ET_cryo_20_180':{},'LISA_capture_1500000':{}}
    # Original quadrature, ET response corrected at fixed samples and source.
    for k in ['capture_n1','ecc_e0.95','ecc_e0.9']:
        tp = params[k]
        t = np.linspace(tp['t_cross'],850.,180)
        et = d['ET-10km-cryo-tri']
        W = OriginalLike(compute_acf_toeplitz(et,t*20*am.M_SEC))
        sig = tail(t,tp)*am.strain_scale(20.,100.)
        revised = np.linalg.norm(W.whiten(sig))*100/5
        posted = old['printed_old_ET_cryo_M20_Mpc'][k]
        out['ET_cryo_20_180'][k] = dict(posted=posted,
            analytic=posted/(math.sqrt(2)*abs(math.cos(tp['phi_t']))),
            corrected_only=revised)
    dl = am.luminosity_distance_mpc(.5)
    tp = params['capture_n1']
    det = d['LISA']
    M = 1.5e6
    sc = am.strain_scale(M,dl)
    aq = tp['Aq15']*math.exp(-am.G220_SCHW*35.)*sc
    pq = tp['pq15']+am.W220_SCHW*35.
    for n in (220,880):
        t = np.linspace(50.,800.,n)
        like = OriginalLike(compute_acf_toeplitz(det,t*M*am.M_SEC))
        y = (aq*np.exp(-am.G220_SCHW*(t-50.)-1j*(am.W220_SCHW*(t-50.)+pq))
             + (tp['A200']*sc)*((t+tp['c_t'])/(200.+tp['c_t']))**tp['p_t']*np.exp(1j*tp['phi_t']))
        old_mle = bias_calc(like,t,y.real,y.imag,aq,pq,True,False,50.)
        tight = bias_calc(like,t,y.real,y.imag,aq,pq,True,False,50.,1e-11)
        update = biases(det,t,like,tp,'capture_n1')['tail_only']
        _,like2 = am.build_td_like(det,M,50.,800.,n)
        alt = biases(det,t,like2,tp,'capture_n1')['tail_only']
        out['LISA_capture_1500000'][str(n)] = dict(posted_method=old_mle,
            tighter_xtol=tight, new_fit_old_cov=update, new_fit_new_cov=alt)
    # Hold the posted fit parameters fixed to reproduce the two other
    # low-mass examples. Check endpoint and midpoint effects separately.
    out['sampling'] = {}
    for name,M,k in [('ET-D-tri',50,'rad_D400'),('LISA',450000,'ecc_e0.9')]:
        rec = {}
        for mode,samples in [('inclusive',[220,440,880,1760,3520,7040]),
                             ('midpoint',[880,1760,3520,7040,14080,28160])]:
            rec[mode] = {}
            for n in samples:
                t,like = am.record(d[name],M,50.,800.,n,midpoint=mode=='midpoint')
                row = biases(d[name],t,like,params[k],k)['tail_only']
                rec[mode][str(n)] = row['rho_crit_1sigma']
        out['sampling'][k] = rec
    out['other_detectors'] = historical_distances(d,params)
    return out


if __name__ == '__main__':
    result = control()
    with open(os.path.join(am.OUT_DIR,'review_controls.json'),'w') as f:
        json.dump(result,f,indent=2,allow_nan=False)
    print(json.dumps(result,indent=2))
