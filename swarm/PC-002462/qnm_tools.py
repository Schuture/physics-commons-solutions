#!/usr/bin/env python3
"""Oscillatory fits, rational filters and local news slopes.

The matched-order comparison uses raw news. Only the zero-spin
frequencies enter its auxiliary ringdown check. The interpolated Kerr
frequencies of the survey are approximate diagnostic inputs.
"""
from __future__ import annotations

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.signal import savgol_filter


def kerr_qnm_freq(ell: int, m: int, n: int, chi_f: float) -> complex:
    """Interpolate positive-frequency anchors for a damped exp(-i omega u).

    These are the original survey inputs. In particular the zero-spin
    (2,0) fundamental and first overtone are given below in units of Mf.
    """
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
    if (ell, m, n) not in TABLE or not 0 <= chi_f <= 0.98:
        raise ValueError(f"Missing frequency for ({ell},{m},{n}), spin={chi_f}")
    tb = TABLE[(ell, m, n)]
    xs = np.array(sorted(tb))
    ys_r = np.array([tb[x].real for x in xs])
    ys_i = np.array([tb[x].imag for x in xs])
    return complex(CubicSpline(xs, ys_r)(chi_f), CubicSpline(xs, ys_i)(chi_f))


def apply_rational_filter(u: np.ndarray, y: np.ndarray, freqs: list[complex], apply_shift: bool = True):
    """Time-domain filter H(Omega)=(Omega-w)/(Omega-conj(w)) for each pole.

    For w=omega_R-i gamma, v=z-y satisfies v'+i conj(w) v=2 gamma y.
    Integrate backwards with v(u_end)=0 using the exponential moments
    of linearly interpolated y. The terminal condition can leave a
    transient near the end of a short waveform. For slowly varying y,
    z(u) is approximately (w/conj(w))*y(u+2 gamma/abs(w)**2).
    """
    u = np.asarray(u, dtype=np.float64)
    z = np.asarray(y, dtype=np.complex128).copy()
    total_shift = 0.0
    du = np.diff(u)
    if not np.all(du > 0) or u.shape != z.shape:
        raise ValueError("Expected increasing times and one signal value per sample")
    for w in freqs:
        gamma = -w.imag
        if gamma <= 0:
            raise ValueError(f"Expected Im(w) < 0 for damped QNM, got {w}")
        v = np.zeros_like(z)
        # I0 and I1 integrate exp(a t) and t exp(a t), respectively,
        # with t normalized to [0,1] on each time step.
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
