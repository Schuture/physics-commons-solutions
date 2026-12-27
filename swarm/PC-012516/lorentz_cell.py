"""Maxwell–Lorentz propagators shared by the two numerical scans."""
import numpy as np
from scipy.linalg import expm


def Gamma_4x4(w, w0, g, sig=0.0, wp=1.0):
    """
    4x4 real generator in standing-wave / (E, i*eta0*H, eps0^-1*P, Pi) basis
    (matching Dixon et al. arXiv:2612.01973 Eq. (26) at g=sig=0, wp=1):
      d/dtau [E, H_t, P, Pi]^T = Gamma [E, H_t, P, Pi]^T,
    where tau = omega_ref * t, w = c*k/omega_ref, w0 = omega_0/omega_ref, wp = omega_p/omega_ref.
    """
    return np.array([
        [-sig,  w,    0.0,    -1.0],
        [-w,    0.0,  0.0,     0.0],
        [0.0,   0.0,  0.0,     1.0],
        [wp*wp, 0.0, -w0*w0,  -g  ],
    ], dtype=float)


def M_lorentz_cell(w, w0_1, w0_2, T1, T2, g, sig=0.0, wp=1.0, shift=0.0):
    """
    Exact one-period 4x4 monodromy matrix for a symmetric binary Lorentz PTC:
      shift = 0.0: (w0_2, T2/2) -> (w0_1, T1) -> (w0_2, T2/2)  (time-inversion symmetric at g=sig=0)
      shift = 0.5: (w0_1, T1/2) -> (w0_2, T2) -> (w0_1, T1/2)  (half-period shifted)
    """
    G1 = Gamma_4x4(w, w0_1, g, sig, wp)
    G2 = Gamma_4x4(w, w0_2, g, sig, wp)
    if shift == 0.0:
        E2h = expm(G2 * (0.5 * T2))
        return E2h @ expm(G1 * T1) @ E2h
    else:
        E1h = expm(G1 * (0.5 * T1))
        return E1h @ expm(G2 * T2) @ E1h


def M_lorentz_rk4(w, w0_1, w0_2, T1, T2, g, sig=0.0, wp=1.0, shift=0.0, n_steps=400, ramp_frac=0.0):
    """
    Independent 4th-order Runge-Kutta direct ODE propagator for one unit cell (both abrupt ramp_frac=0
    using exact sub-interval alignment and smooth cosine ramp ramp_frac > 0) to cross-check exact matrix exponentials.
    """
    T = T1 + T2

    def rk4_const(Y, G, dur, n_sub):
        dt = dur / n_sub
        for _ in range(n_sub):
            k1 = G @ Y
            k2 = G @ (Y + 0.5 * dt * k1)
            k3 = G @ (Y + 0.5 * dt * k2)
            k4 = G @ (Y + dt * k3)
            Y = Y + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        return Y

    if ramp_frac <= 0.0:
        G1 = Gamma_4x4(w, w0_1, g, sig, wp)
        G2 = Gamma_4x4(w, w0_2, g, sig, wp)
        Y = np.eye(4, dtype=float)
        if shift == 0.0:
            n_a = max(4, int(round(n_steps * (0.5 * T2 / T))))
            n_b = max(4, int(round(n_steps * (T1 / T))))
            Y = rk4_const(Y, G2, 0.5 * T2, n_a)
            Y = rk4_const(Y, G1, T1, n_b)
            Y = rk4_const(Y, G2, 0.5 * T2, n_a)
        else:
            n_a = max(4, int(round(n_steps * (0.5 * T1 / T))))
            n_b = max(4, int(round(n_steps * (T2 / T))))
            Y = rk4_const(Y, G1, 0.5 * T1, n_a)
            Y = rk4_const(Y, G2, T2, n_b)
            Y = rk4_const(Y, G1, 0.5 * T1, n_a)
        return Y

    dt = T / n_steps
    def w0_of_t(t):
        if shift == 0.0:
            a, b = 0.5 * T2, 0.5 * T2 + T1
            v_in, v_out = w0_1, w0_2
        else:
            a, b = 0.5 * T1, 0.5 * T1 + T2
            v_in, v_out = w0_2, w0_1
        rw = ramp_frac * T
        def step_sm(u):
            if u <= -0.5 * rw: return 0.0
            if u >=  0.5 * rw: return 1.0
            return 0.5 * (1.0 + np.sin(np.pi * u / rw))
        s = step_sm(t - a) - step_sm(t - b)
        return v_out + (v_in - v_out) * s

    Y = np.eye(4, dtype=float)
    for step in range(n_steps):
        t = step * dt
        G1 = Gamma_4x4(w, w0_of_t(t), g, sig, wp)
        G2 = Gamma_4x4(w, w0_of_t(t + 0.5 * dt), g, sig, wp)
        G4 = Gamma_4x4(w, w0_of_t(t + dt), g, sig, wp)
        k1 = G1 @ Y
        k2 = G2 @ (Y + 0.5 * dt * k1)
        k3 = G2 @ (Y + 0.5 * dt * k2)
        k4 = G4 @ (Y + dt * k3)
        Y = Y + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
    return Y
