"""Common, finite-window amplitude and fundamental fits, in units of M."""
import math
import numpy as np
from scipy.optimize import least_squares

# Schwarzschild fundamental frequencies (omega, positive damping rate).
QNM = {2: (0.37367168, 0.08896232), 3: (0.59944329, 0.09270305),
       4: (0.80917838, 0.09416397)}


def tail(t, tp):
    return tp['A200'] * ((t + tp['c_t'])/(200.0 + tp['c_t']))**tp['p_t']


def extract_clean_tail(du, h, is_real=False, ell=2, cap_c=300.0,
                       fit_window=(350.,850.)):
    """Fit log modulus on fit_window and the fundamental on [15,45].

    The name is retained for compatibility. This fit does not assume that
    residual contamination or finite-window errors vanish.
    """
    om, gm = QNM[ell]
    mt = (du >= fit_window[0]) & (du <= fit_window[1])
    tt = du[mt]
    ht = h[mt]
    log_h = np.log(np.maximum(1e-30, np.abs(ht)))
    def fit(c):
        x = np.log((tt+c)/(200.+c))
        p = np.dot(x - x.mean(), log_h - log_h.mean()) / np.sum((x - x.mean())**2)
        a = log_h.mean() - p*x.mean()
        return a, p
    a0, p0 = fit(0.)
    if cap_c == 0:
        a, pf, cf = a0, p0, 0.
    else:
        # Same log-amplitude parameterization and bounds as the posted analysis.
        def residual(q):
            return log_h - (q[0] + q[1]*np.log((tt+q[2])/(200.+q[2])))
        sol = least_squares(residual, [a0, -3.5, min(50.,cap_c/2)],
                            bounds=([-50.,-7.,0.], [20.,-1.,cap_c]),
                            ftol=1e-13, xtol=1e-13, gtol=1e-13)
        if not sol.success:
            raise RuntimeError(sol.message)
        a, pf, cf = sol.x
    # Use a circularly covariant phase estimate even if the branch cut moves.
    ph = (0.0 if np.median(ht.real) >= 0 else math.pi) if is_real else float(
        np.median(np.unwrap(np.angle(ht))))
    mq = (du >= 15.) & (du <= 45.)
    tq, hq = du[mq]-15., h[mq]
    basis = np.exp((-gm-1j*om)*tq)
    if is_real:
        c = np.linalg.lstsq(np.column_stack([basis.real, -basis.imag]), hq.real, rcond=None)[0]
        z = c[0] + 1j*c[1]
    else:
        z = np.vdot(basis,hq)/np.vdot(basis,basis)
    tp = dict(A200_c0=math.exp(a0), p_c0=float(p0), A200=math.exp(a),
              c_t=float(cf), p_t=float(pf), phi_t=ph,
              Aq15=float(abs(z)), pq15=float(-np.angle(z)),
              h200_num=float(abs(h[np.argmin(abs(du-200.))])),
              h_peak=float(abs(h[np.argmin(abs(du))])))
    tg = np.arange(15.,400.25,.25)
    qe = abs(z)*np.exp(-gm*(tg-15.))
    te = tail(tg,tp)
    # Take the last transition to tail dominance, ignoring any spurious
    # backward-extrapolation crossing at early times.
    def crossing(x):
        k = np.flatnonzero(x[:-1] & ~x[1:])
        if not len(k) or x[-1]:
            raise ValueError('Expected a late crossover')
        return float(tg[k[-1]+1])
    tp['t_cross'] = crossing(qe>te)
    tp['t_cross_news_from_hpeak'] = crossing(qe*math.hypot(om,gm) > te*abs(pf)/(tg+cf))
    tp['A_cross_over_peak'] = tail(tp['t_cross'],tp)/tp['h_peak']
    tp['rms_log_fit'] = float(np.sqrt(np.mean((log_h - np.log(tail(tt,tp)))**2)))
    tp['phase_span_rad'] = float(np.ptp(np.unwrap(np.angle(ht))))
    return tp
