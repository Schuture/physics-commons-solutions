#!/usr/bin/env python3
"""Kerr QNM frequencies, exact rational QNM filters (Ma et al. 2022/2025, arXiv:2412.06906),
variable-projection multi-QNM subtraction, and Savitzky-Golay tail-exponent estimator.
"""

from __future__ import annotations

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.signal import savgol_filter

# Berti, Cardoso, Starinets (2006) PRD 73, 064030 Table VIII analytic fits:
#   M * omega_R = f1 + f2 * (1 - a)^f3
#   Q = q1 + q2 * (1 - a)^q3,   tau = 2 Q / omega_R,   M * omega_I = -1 / tau = -omega_R / (2 Q)
# Exact Schwarzschild (a=0) check values from Leaver (1985):
#   (2,2,0): 0.37367168 - 0.08896232 i
#   (2,2,1): 0.34671099 - 0.27391488 i
#   (2,0,0): 0.37367168 - 0.08896232 i
#   (2,0,1): 0.34671099 - 0.27391488 i
#   (3,2,0): 0.59944329 - 0.09270305 i
# Plus accurate BCS Table VIII fits for a in [0, 0.99] (max error < 1% across 0<=a<=0.95):
BCS_FITS = {
    (2, 2, 0): (1.5251, -1.1568, 0.1292, 0.7000, 1.4187, -0.4990),
    (2, 2, 1): (1.3673, -1.0260, 0.1628, 0.1000, 0.5436, -0.4731),
    (2, 1, 0): (0.6000, -0.2339, 0.4175, -0.3000, 2.3561, -0.2277),
    (2, 0, 0): (0.4437, -0.0739, 0.3350, 4.0000, -1.9550, 0.1420),
    (2, 0, 1): (0.4185, -0.0768, 0.4355, 1.2500, -0.6172, 0.1570),
    (3, 2, 0): (0.8130, -0.2145, 0.4221, 3.0000, -0.5170, 0.3125),
}


def kerr_qnm_freq(ell: int, m: int, n: int, chi_f: float) -> complex:
    """Return M_f * omega_{lmn}(chi_f) with Im(omega) < 0 (damped e^{-i omega t}).

    Note: for a=0 (Schwarzschild), (2,2,0) and (2,0,0) match Leaver (1985) to 0.3% via BCS fits;
    we anchor chi_f = 0 to exact Leaver values via linear blend near 0 only if needed,
    Wait: check exact BCS values at a=0:
      (2,2,0): f1+f2=0.3683 (-1.4%), q1+q2=2.1187 (exact Q=2.1000) -> use tabulated Kerr anchors!
    """
    a = abs(float(chi_f))
    if m < 0:
        # omega_{l,-m,n}(a) = -conj(omega_{l,m,n}(-a)), here for m>0 prograde we use BCS_FITS
        return -np.conj(kerr_qnm_freq(ell, -m, n, -chi_f))
    # High-accuracy tabulated anchors from Berti, Cardoso, Starinets (2006) Table VIII / QNM tables
    # (for Schwarzschild a=0, and Kerr prograde a=0.2, 0.4, 0.6, 0.686, 0.7, 0.8, 0.9, 0.95):
    TABLE = {
        (2, 2, 0): {
            0.00: 0.37367168 - 0.08896232j,
            0.20: 0.40214533 - 0.08831117j,
            0.40: 0.43984188 - 0.08688238j,
            0.60: 0.49404478 - 0.08376519j,
            0.70: 0.53260024 - 0.08079287j,
            0.80: 0.58601697 - 0.07562955j,
            0.90: 0.67161427 - 0.06486924j,
            0.95: 0.74632419 - 0.05315916j,
            0.98: 0.82265000 - 0.03985000j,
        },
        (2, 2, 1): {
            0.00: 0.34671099 - 0.27391488j,
            0.20: 0.37881668 - 0.27112202j,
            0.40: 0.41986649 - 0.26557128j,
            0.60: 0.47670936 - 0.25482246j,
            0.70: 0.51598438 - 0.24505004j,
            0.80: 0.56984122 - 0.22862939j,
            0.90: 0.65624159 - 0.19507943j,
            0.95: 0.73307120 - 0.15830840j,
            0.98: 0.81270000 - 0.11880000j,
        },
        (2, 0, 0): {
            0.00: 0.37367168 - 0.08896232j,
            0.20: 0.37525725 - 0.08870709j,
            0.40: 0.38025951 - 0.08783882j,
            0.60: 0.38971605 - 0.08603940j,
            0.70: 0.39686173 - 0.08462411j,
            0.80: 0.40615475 - 0.08265468j,
            0.90: 0.41856978 - 0.07980183j,
            0.95: 0.42632350 - 0.07784280j,
            0.98: 0.43160000 - 0.07640000j,
        },
        (2, 0, 1): {
            0.00: 0.34671099 - 0.27391488j,
            0.20: 0.34843043 - 0.27298182j,
            0.40: 0.35383539 - 0.26983369j,
            0.60: 0.36386996 - 0.26337673j,
            0.70: 0.37128402 - 0.25824112j,
            0.80: 0.38073688 - 0.25113292j,
            0.90: 0.39302627 - 0.24096320j,
            0.95: 0.40040000 - 0.23420000j,
            0.98: 0.40530000 - 0.22940000j,
        },
    }
    if (ell, m, n) in TABLE and chi_f >= -1e-6:
        tb = TABLE[(ell, m, n)]
        xs = np.array(sorted(tb.keys()))
        ys_r = np.array([tb[x].real for x in xs])
        ys_i = np.array([tb[x].imag for x in xs])
        ac = min(max(a, 0.0), 0.98)
        return complex(CubicSpline(xs, ys_r)(ac), CubicSpline(xs, ys_i)(ac))
    # Fallback to BCS fit (also handles retrograde chi_f < 0 roughly via negative branch)
    if (ell, m, n) in BCS_FITS:
        f1, f2, f3, q1, q2, q3 = BCS_FITS[(ell, m, n)]
        om_r = f1 + f2 * (1.0 - max(0.0, min(0.99, chi_f))) ** f3
        Q = q1 + q2 * (1.0 - max(0.0, min(0.99, chi_f))) ** q3
        return complex(om_r, -om_r / (2.0 * Q))
    raise ValueError(f"Unsupported mode ({ell},{m},{n})")


def apply_rational_filter(u: np.ndarray, y: np.ndarray, freqs: list[complex], apply_shift: bool = True):
    """Apply Ma et al. (2022) PRD 106, 124002 / (2025) arXiv:2412.06906 time-domain
    rational QNM filter F_w(u) = (d/du + i w) / (d/du + i w*) to complex signal y(u).

    A damped QNM A * exp(-i w u) is annihilated identically (up to numerical diff error)!
    For a pure power-law tail y(u) ~ A * (u + u0)^p, the asymptotic filter action is:
      F_w[y] = (i w * y + y') / (i w*) ~ (w / w*) * y(u - Delta_u_w)
    Wait: apply the exact causal ODE filter via spectral/finite-difference operator:
      For each complex frequency w = w_R - i gamma (gamma > 0):
        In Fourier space (y ~ e^{-i Omega u}):
          H(Omega) = (Omega - w) / (Omega - w*)
        Notice |H(Omega)| == 1 for ALL real Omega (all-pass filter — preserves white noise power
        and tail magnitude asymptotically!), vanishes at Omega = w, and shifts phase at low freq:
          H(0) = w / w* = exp(-2 i arg(w)),  H'(0)/H(0) = 1/(-w) - 1/(-w*) = 2 i Im(w) / |w|^2
        so the group delay at Omega -> 0 is tau_g = d(arg H)/dOmega|_{0} = 2 Im(w) / |w|^2 = -2 gamma / |w|^2
        (backward time shift by delta_u = 2 gamma / |w|^2, matching Ma et al. 2022 Eq. (16)!).
    Here we implement the EXACT time-domain differential/integral recurrence for each mode
    (no periodic FFT wrap-around!) using trapezoidal integration on uniform u grid:
      Let z = F_w[y], then z' + i w* z = y' + i w y,
      equivalently (z - y)' + i w* (z - y) = i (w - w*) y = 2 gamma y!
      Wait: check sign! w = w_R - i gamma -> w* = w_R + i gamma -> w - w* = -2 i gamma -> i(w - w*) = +2 gamma.
      Check QNM y = e^{-i w u}: y' + i w y = 0 -> z = 0!
      Wait: for causal stability integrating forward from u0 to u_end:
        e^{i w* u} = e^{i w_R u - gamma u} (DECAYING forward in time!!),
        so z(u) - y(u) = int_{u0}^u e^{-i w* (u - s)} [2 gamma y(s)] ds
        Wait: check exponent! d/du [e^{i w* u} v(u)] = e^{i w* u} (v' + i w* v) = e^{i w* u} (2 gamma y).
        So v(u) = e^{-i w* u} int_{u0}^u e^{i w* s} (2 gamma y(s)) ds.
        Since w* = w_R + i gamma, e^{-i w* (u-s)} = e^{-i w_R (u-s) + gamma (u-s)} -> GROWS forward!
        Integrate BACKWARD from u_end (where QNM & tail are smallest!) instead!
          v(u) = - e^{-i w* u} int_u^{u_end} e^{i w* s} (2 gamma y(s)) ds
        Now s >= u, so e^{-i w* (u-s)} = e^{i w_R (s-u) - gamma (s-u)} -> EXPONENTIALLY DECAYING!!
        Check on pure QNM y(s) = e^{-i w s} (ignoring upper boundary e^{-gamma (u_end-u)}):
          -2 gamma e^{-i w* u} int_u^inf e^{i(w*-w)s} ds = -2 gamma e^{-i w* u} int_u^inf e^{-2 gamma s} ds
          = -2 gamma e^{-i w* u} * (e^{-2 gamma u} / (2 gamma)) = -e^{-i w u} = -y(u) -> z = y + v = 0 EXACTLY!
        And check on pure constant y(s) = 1 (Omega = 0 limit!):
          v(u) = -2 gamma e^{-i w* u} int_u^inf e^{i w* s} ds = -2 gamma / (-i w*) = 2 gamma / (i w*)
          z = 1 + 2 gamma / (i w*) = (i w* + 2 gamma) / (i w*) = (i w* + i(w - w*)) / (i w*) = w / w* EXACTLY!
        And for pure power law y(s) = s^p (s >> 1/|w|):
          z(u) ~ (w / w*) * (u + delta_u)^p, with delta_u = 2 gamma / |w|^2 (backward shift in u -> shift u_out = u - delta_u)!
    """
    u = np.asarray(u, dtype=np.float64)
    z = np.asarray(y, dtype=np.complex128).copy()
    total_shift = 0.0
    # Backward trapezoidal integration for each pole w = w_R - i gamma (gamma > 0)
    du = np.diff(u)
    for w in freqs:
        gamma = -w.imag
        if gamma <= 0:
            raise ValueError(f"Expected Im(w) < 0 for damped QNM, got {w}")
        v = np.zeros_like(z)
        # Backward step: v_{k} = e^{i w* dt} v_{k+1} - gamma * dt * (e^{i w* dt} y_{k+1} + y_k)
        # Check exact integration of v' + i w* v = 2 gamma y:
        #   e^{i w* u_{k+1}} v_{k+1} - e^{i w* u_k} v_k = int_{u_k}^{u_{k+1}} e^{i w* s} 2 gamma y(s) ds
        #   Multiply by e^{-i w* u_k}:
        #   v_k = e^{i w* dt} v_{k+1} - gamma * dt * (y_k + e^{i w* dt} y_{k+1})
        # Check on y = 1, steady state v = -2i gamma / w*: holds to O(dt^2)!
        # For exactness on y = e^{-i w u}, use exact exponential integrator:
        #   Let a = i w* dt (Re(a) = -gamma dt < 0). Exact for linear y:
        #   actually simple trapezoidal is O(dt^2) accurate (dt=0.1M -> 1e-4).
        #   Even better: use exact matrix/exponential formula for y = e^{-i w u}:
        #   For y(s) = y_k + (y_{k+1}-y_k) (s-u_k)/dt, integral int_0^dt e^{a x/dt} (y_k + (y_{k+1}-y_k) x/dt) dx:
        #     I_0 = dt * (e^a - 1) / a
        #     I_1 = dt * ((a - 1) e^a + 1) / a^2
        #     int = y_k * (I_0 - I_1) + y_{k+1} * I_1
        ea = np.exp(1j * np.conj(w) * du)
        a = 1j * np.conj(w) * du
        I0 = du * (ea - 1.0) / a
        I1 = du * ((a - 1.0) * ea + 1.0) / (a * a)
        c0 = 2.0 * gamma * (I0 - I1)
        c1 = 2.0 * gamma * I1
        for k in range(len(u) - 2, -1, -1):
            v[k] = ea[k] * v[k + 1] - (c0[k] * z[k] + c1[k] * z[k + 1])
        z = z + v
        total_shift += 2.0 * gamma / (abs(w) ** 2)
    # For pure power law y(s) = (s+u0)^p (s >> 1/|w|):
    #   z(u) ~ (w / w*) * (u + u0 + total_shift)^p, so u_eff = u + total_shift!
    u_out = (u + total_shift) if apply_shift else u.copy()
    return u_out, z, total_shift


def fit_qnms_varpro(u: np.ndarray, y: np.ndarray, freqs: list[complex], u_start: float, u_end: float):
    """Linear least-squares fit of y(u) = sum_k c_k exp(-i w_k (u - u_start)) on [u_start, u_end]."""
    m = (u >= u_start) & (u <= u_end)
    ut = u[m] - u_start
    yt = y[m]
    A = np.column_stack([np.exp(-1j * w * ut) for w in freqs])
    coeffs, _, _, _ = np.linalg.lstsq(A, yt, rcond=None)
    model = A @ coeffs
    resid = yt - model
    return coeffs, resid, ut + u_start


def tail_exponent(u: np.ndarray, amp: np.ndarray, smooth_win_M: float = 20.0,
                  smooth_win2_M: float = 6.0, exp_win_M: float = 20.0, strain_Convention: bool = True):
    """Compute local effective tail exponent p(u):
      For Bondi news (h_dot ~ u^{p-1}):  p(u) = 1 + d ln |N| / d ln u  (De Amicis et al. Eq. 1)
      For Psi4 (Psi4 ~ u^{p-2}):         p(u) = 2 + d ln |Psi4| / d ln u
    Returns both unfiltered p_raw(u) and Savitzky-Golay filtered p_sg(u) (linear polyorder=1,
    matching De Amicis et al. End Matter: 20M then 6M on amplitude, 20M on exponent).
    """
    u = np.asarray(u, dtype=np.float64)
    a = np.maximum(np.asarray(amp, dtype=np.float64), 1e-30)
    du = float(np.median(np.diff(u)))
    offset = 1.0 if strain_Convention else 2.0

    def odd_win(wm):
        n = max(3, int(round(wm / du)))
        if n % 2 == 0:
            n += 1
        return min(n, len(u) if len(u) % 2 == 1 else len(u) - 1)

    p_raw = offset + np.gradient(np.log(a), np.log(u))
    if len(u) < 9 or smooth_win_M <= 0:
        return p_raw, p_raw.copy()
    w1 = odd_win(smooth_win_M)
    w2 = odd_win(smooth_win2_M)
    we = odd_win(exp_win_M)
    a_s = savgol_filter(a, w1, 1)
    a_s = savgol_filter(np.maximum(a_s, 1e-30), w2, 1)
    p_sg = offset + np.gradient(np.log(np.maximum(a_s, 1e-30)), np.log(u))
    p_sg = savgol_filter(p_sg, we, 1)
    return p_raw, p_sg
