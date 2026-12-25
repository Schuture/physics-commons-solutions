"""Multi-family gravitational-wave IMR + QNM waveform generators and C^k stitching.

All waveforms return detector-frame polarizations (h_plus(t), h_cross(t)) evaluated
at Solar-System-Barycenter (or guiding-center) time t [seconds], with peak at t = 0.
No external network or proprietary data dependencies.
"""
from __future__ import annotations
import math
import numpy as np
from dataclasses import dataclass
from qnm_leaver import G_MSUN_OVER_C3, qnm_freq_tau


def spin_weighted_Y_lm(l: int, m: int, iota: float, phi0: float = 0.0) -> complex:
    """Spin weight s = -2 spherical harmonics _{-2}Y_{lm}(iota, phi0) for l in {2,3,4}."""
    ci, si = np.cos(iota), np.sin(iota)
    c2, s2 = np.cos(0.5 * iota), np.sin(0.5 * iota)
    ep = np.exp(1j * m * phi0)
    if (l, m) == (2, 2):
        return np.sqrt(5.0 / (64.0 * np.pi)) * (1.0 + ci) ** 2 * ep
    if (l, m) == (2, -2):
        return np.sqrt(5.0 / (64.0 * np.pi)) * (1.0 - ci) ** 2 * ep
    if (l, m) == (2, 1):
        return np.sqrt(5.0 / (16.0 * np.pi)) * si * (1.0 + ci) * ep
    if (l, m) == (2, -1):
        return np.sqrt(5.0 / (16.0 * np.pi)) * si * (1.0 - ci) * ep
    if (l, m) == (3, 3):
        return -np.sqrt(21.0 / (2.0 * np.pi)) * (c2 ** 5) * s2 * ep
    if (l, m) == (3, -3):
        return np.sqrt(21.0 / (2.0 * np.pi)) * (s2 ** 5) * c2 * ep
    if (l, m) == (4, 4):
        return 3.0 * np.sqrt(7.0 / (2.0 * np.pi)) * (c2 ** 6) * (s2 ** 2) * ep
    if (l, m) == (4, -4):
        return 3.0 * np.sqrt(7.0 / (2.0 * np.pi)) * (s2 ** 6) * (c2 ** 2) * ep
    raise ValueError(f"Unsupported (l,m)=({l},{m})")


def mode_polarization_factors(l: int, m: int, iota: float, phi0: float = 0.0) -> tuple[complex, complex]:
    """For equatorial-symmetric aligned-spin binary (h_{l,-m} = (-1)^l h_{lm}^*),
    return complex factors (P_plus, P_cross) such that if h_{lm}(t) = A e^{-t/tau} e^{-i(2pi f t - phi)},
    then h_+(t) = Re[P_+ h_{lm}(t)], h_x(t) = Re[P_x h_{lm}(t)].

    Derived from h_+ - i h_x = Y_{lm} h_{lm} + Y_{l,-m} (-1)^l h_{lm}^*.
    """
    Yp = spin_weighted_Y_lm(l, m, iota, phi0)
    Ym = spin_weighted_Y_lm(l, -m, iota, phi0)
    sgn = (-1.0) ** l
    # h_+ = 0.5 * (Y_p h + Y_m^* sgn h + c.c.) = Re[(Y_p + sgn * Y_m^*) h]
    # h_x = (i/2) * (Y_p h - Y_m^* sgn h - c.c.) = Re[i * (Y_p - sgn * Y_m^*) h]
    P_plus = Yp + sgn * np.conj(Ym)
    P_cross = 1j * (Yp - sgn * np.conj(Ym))
    return P_plus, P_cross


@dataclass
class QNMMode:
    l: int
    m: int
    n: int
    f_hz: float
    tau_s: float
    amp: float  # amplitude of h_{lmn}(t) at t_start
    phi: float  # phase at t_start: h_{lmn} = amp * exp(-dt/tau) * exp(-i*(2pi f dt - phi))
    iota: float = np.pi / 3.0
    phi0: float = 0.0

    def eval_pol(self, t: np.ndarray, t_start: float) -> tuple[np.ndarray, np.ndarray]:
        dt = t - t_start
        h_lm = self.amp * np.exp(-dt / self.tau_s) * np.exp(-1j * (2.0 * np.pi * self.f_hz * dt - self.phi))
        Pp, Px = mode_polarization_factors(self.l, self.m, self.iota, self.phi0)
        return np.real(Pp * h_lm), np.real(Px * h_lm)

    def eval_derivs_at_start(self, max_order: int = 4) -> tuple[np.ndarray, np.ndarray]:
        """Exact analytical derivatives d^k/dt^k (h_+, h_x) at t = t_start^+."""
        s = -1.0 / self.tau_s - 1j * 2.0 * np.pi * self.f_hz
        z0 = self.amp * np.exp(1j * self.phi)
        Pp, Px = mode_polarization_factors(self.l, self.m, self.iota, self.phi0)
        dp = np.zeros(max_order + 1)
        dx = np.zeros(max_order + 1)
        sk = 1.0 + 0j
        for k in range(max_order + 1):
            zk = z0 * sk
            dp[k] = np.real(Pp * zk)
            dx[k] = np.real(Px * zk)
            sk *= s
        return dp, dx


def eval_qnm_sum(t: np.ndarray, t_start: float, modes: list[QNMMode]) -> tuple[np.ndarray, np.ndarray]:
    hp = np.zeros_like(t, dtype=float)
    hx = np.zeros_like(t, dtype=float)
    for md in modes:
        p, x = md.eval_pol(t, t_start)
        hp += p
        hx += x
    return hp, hx


def qnm_sum_derivs(modes: list[QNMMode], max_order: int = 4) -> tuple[np.ndarray, np.ndarray]:
    dp = np.zeros(max_order + 1)
    dx = np.zeros(max_order + 1)
    for md in modes:
        p, x = md.eval_derivs_at_start(max_order)
        dp += p
        dx += x
    return dp, dx


def c_inf_bump(x: np.ndarray) -> np.ndarray:
    """Smooth C^infty step function from 0 (x <= 0) to 1 (x >= 1)."""
    out = np.zeros_like(x, dtype=float)
    mid = (x > 0.0) & (x < 1.0)
    xm = x[mid]
    f1 = np.exp(-1.0 / xm)
    f2 = np.exp(-1.0 / (1.0 - xm))
    out[mid] = f1 / (f1 + f2)
    out[x >= 1.0] = 1.0
    return out


def _hermite_collar(t: np.ndarray, t_start: float, delta: float,
                    val_pre_fn, val_rd_derivs: np.ndarray, k_cont: int) -> np.ndarray:
    """Modify f_pre on [t_start - delta, t_start] so composite matches f_rd to C^{k_cont}.

    For k_cont >= 0, we add a correction polynomial on s = (t - t_start)/delta in [-1, 0]:
      corr(s) = (1 + s)^{k_cont+1} * sum_{j=0}^{k_cont} c_j s^j
    so corr and its first k_cont derivatives vanish at s = -1 (t = t_start - delta),
    and d^r/dt^r (f_pre + corr)(t_start) = val_rd_derivs[r] for r = 0..k_cont.
    """
    out = val_pre_fn(t)
    # Estimate derivatives of f_pre at t_start using accurate central finite differences
    h = min(delta * 1e-3, 1e-3 * delta)
    # Better: use step adaptive to t_start timescale
    # Compute derivatives via polynomial fit on small Chebyshev stencil left of t_start
    pts = t_start + delta * (-0.005 * np.arange(k_cont + 5, dtype=float))
    vals = val_pre_fn(pts)
    u = (pts - t_start) / delta
    coef = np.polyfit(u, vals, deg=min(k_cont + 3, len(u) - 1))
    # Derivative r w.r.t. s = u at u = 0 is r! * coef[-(r+1)]
    pre_d_s = np.array([math.factorial(r) * coef[-(r + 1)] for r in range(k_cont + 1)])
    rd_d_s = np.array([val_rd_derivs[r] * (delta ** r) for r in range(k_cont + 1)])
    target = rd_d_s - pre_d_s

    # Solve triangular linear system for c_0..c_{k_cont} in (1+s)^{k+1} * sum c_j s^j
    # Expand (1+s)^{k+1} = sum_{p=0}^{k+1} binom(k+1, p) s^p
    A = np.zeros((k_cont + 1, k_cont + 1))
    for r in range(k_cont + 1):
        for j in range(k_cont + 1):
            p = r - j
            if 0 <= p <= k_cont + 1:
                A[r, j] = math.factorial(r) * math.comb(k_cont + 1, p)
    c = np.linalg.solve(A, target)

    mask = (t >= t_start - delta) & (t <= t_start)
    if np.any(mask):
        s = (t[mask] - t_start) / delta
        poly = np.zeros_like(s)
        for j, cj in enumerate(c):
            poly += cj * (s ** j)
        out[mask] += ((1.0 + s) ** (k_cont + 1)) * poly
    return out


def make_benchmark_modes(M_det_msun: float, q: float = 2.0, chi1: float = 0.5, chi2: float = 0.5,
                         t_start_M: float = 10.0, iota: float = np.pi / 3.0, phi0: float = 0.4,
                         mode_set: str = "220", A_scale: float = 1e-19,
                         phi_seed: float = 0.7) -> tuple[list[QNMMode], float, float]:
    """Build Kerr QNM mode list with physically scaled amplitudes at t_start."""
    # Remnant properties for q=2, chi1=chi2=0.5 (matches SXS:BBH:2127 catalog values)
    if abs(q - 2.0) < 1e-6 and abs(chi1 - 0.5) < 1e-6 and abs(chi2 - 0.5) < 1e-6:
        Mf_over_M = 0.94480443356
        chi_f = 0.8048
    elif abs(q - 1.0) < 1e-6 and abs(chi1) < 1e-6 and abs(chi2) < 1e-6:
        Mf_over_M = 0.95162
        chi_f = 0.68646
    else:
        # Approximate Hofmann-Barausse-Rezzolla for general aligned-spin tests
        eta = q / (1.0 + q) ** 2
        chi_eff = (q * q * chi1 + chi2) / (1.0 + q) ** 2
        chi_f = float(np.clip(2.0 * np.sqrt(3.0) * eta - 3.871 * eta**2 + 4.028 * eta**3 + 0.95 * chi_eff, 0.0, 0.95))
        Mf_over_M = float(1.0 - (0.048 + 0.06 * chi_eff) * (4.0 * eta))
    M_s = M_det_msun * G_MSUN_OVER_C3
    Mf_msun = Mf_over_M * M_det_msun
    t_start = t_start_M * M_s

    def add_mode(l, m, n, rel_amp_at_10M, phi_off):
        f, tau = qnm_freq_tau(l, m, n, Mf_msun, chi_f)
        # Scale relative amplitude from 10M to t_start_M
        amp = A_scale * rel_amp_at_10M * np.exp(-(t_start_M - 10.0) * M_s / tau)
        return QNMMode(l, m, n, f, tau, amp, phi_seed + phi_off, iota=iota, phi0=phi0)

    if mode_set == "220":
        modes = [add_mode(2, 2, 0, 1.0, 0.0)]
    elif mode_set == "220+221":
        # At t_start = 10M, A_221/A_220 ~ 0.35; at t_start = 0M it rises strongly (~1.8)
        modes = [add_mode(2, 2, 0, 1.0, 0.0), add_mode(2, 2, 1, 0.38, 1.25)]
    elif mode_set == "multimode":
        modes = [
            add_mode(2, 2, 0, 1.0, 0.0),
            add_mode(3, 3, 0, 0.28, -0.85),
            add_mode(2, 1, 0, 0.14, 1.70),
            add_mode(4, 4, 0, 0.09, 2.30),
        ]
    elif mode_set == "220+330":
        modes = [add_mode(2, 2, 0, 1.0, 0.0), add_mode(3, 3, 0, 0.30, -0.85)]
    else:
        raise ValueError(f"Unknown mode_set={mode_set}")
    return modes, M_s, t_start


def _inspiral_plunge_raw(t: np.ndarray, M_s: float, f_end: float, amp_scale: float,
                         iota: float, phi0: float, phi_end: float, t_start: float,
                         family: str = "pn_imr") -> tuple[np.ndarray, np.ndarray]:
    """Generate realistic pre-ringdown waveform for t <= t_start, peaking near t = 0."""
    # Geometric time relative to peak t = 0
    x = t / M_s
    if family == "pn_imr":
        # Smooth PN-inspired chirp reaching peak amplitude near x = 0 (~2.2x amplitude at 10M)
        # Characteristic amplitude A(x) ~ (1 + (-x)/28)^(-1/4) for x < 0, falling like sech(x/10) past 0
        tau_pk = 10.5
        amp_env = np.where(
            x < 0.0,
            (1.0 + np.abs(x) / 22.0) ** (-0.28),
            1.0 / np.cosh(x / tau_pk),
        )
        # Scale so amplitude at t_start is slightly above the ringdown amplitude at t_start
        amp_0 = amp_scale * 2.15
        amp = amp_0 * amp_env
        # Frequency chirps smoothly from ~0.15 f_end at x = -250 up to f_end near x = +10
        f_inst = f_end * (0.20 + 0.80 * 0.5 * (1.0 + np.tanh((x + 12.0) / 18.0)))
        # Integrate frequency analytically: int 0.5*(1+tanh((x+12)/18)) dx = 0.5*(x + 18*log(cosh((x+12)/18)))
        def phase_int(xv):
            # Numerically stable log(cosh(u)) = |u| + log1p(exp(-2|u|)) - log(2)
            u = (xv + 12.0) / 18.0
            lc = np.abs(u) + np.log1p(np.exp(-2.0 * np.abs(u))) - np.log(2.0)
            return 2.0 * np.pi * f_end * M_s * (0.20 * xv + 0.40 * (xv + 18.0 * lc))
        phase = phase_int(x) - phase_int(t_start / M_s) + phi_end
        Pp, Px = mode_polarization_factors(2, 2, iota, phi0)
        h_lm = amp * np.exp(-1j * phase)
        return np.real(Pp * h_lm), np.real(Px * h_lm)

    elif family == "bob_imr":
        # Backwards-One-Body (McWilliams 2019) style amplitude & frequency evolution!
        # Distinct amplitude and phase history from pn_imr, steeper plunge & asymmetric chirp
        tau_b = 11.8
        amp_env = 1.0 / np.cosh((x + 1.5) / tau_b)
        # Blend in slow PN tail for x < -25 so early inspiral decays realistically as |x|^{-1/4}
        w_tail = 0.5 * (1.0 - np.tanh((x + 28.0) / 8.0))
        pn_tail = 0.42 * (1.0 + np.maximum(0.0, -x - 20.0) / 16.0) ** (-0.25)
        amp = amp_scale * 2.35 * ((1.0 - w_tail) * amp_env + w_tail * pn_tail)
        # BOB frequency: Omega^4 = Omega_i^4 + k * (tanh(x/tau_b) - tanh(x_i/tau_b))
        om_f = 2.0 * np.pi * f_end
        om_i = 0.22 * om_f
        k = 0.5 * (om_f ** 4 - om_i ** 4)
        # Numerically integrate om(t) on a fine 1D grid covering x range
        xmin = min(float(np.min(x)) - 5.0, -400.0)
        xmax = max(float(np.max(x)) + 5.0, t_start / M_s + 5.0)
        xg = np.linspace(xmin, xmax, 16001)
        om_g = (om_i ** 4 + k * (np.tanh((xg + 2.0) / tau_b) + 1.0)) ** 0.25
        # Cumulative integral
        dxg = xg[1] - xg[0]
        ph_g = np.concatenate([[0.0], np.cumsum(0.5 * (om_g[:-1] + om_g[1:])) * (dxg * M_s)])
        ph_start = np.interp(t_start / M_s, xg, ph_g)
        phase = np.interp(x, xg, ph_g) - ph_start + phi_end
        # Add realistic (3,3) subdominant mode contribution in pre-ringdown too!
        Pp22, Px22 = mode_polarization_factors(2, 2, iota, phi0)
        Pp33, Px33 = mode_polarization_factors(3, 3, iota, phi0)
        h22 = amp * np.exp(-1j * phase)
        h33 = 0.32 * amp * np.exp(-1j * (1.5 * phase - 0.8))
        return np.real(Pp22 * h22 + Pp33 * h33), np.real(Px22 * h22 + Px33 * h33)

    elif family == "adversarial_burst":
        # Non-quasicircular adversarial pre-ringdown: eccentric beating + strong narrow burst
        # right inside the TDI mixing window (t_start - 55s to t_start - 8s)!
        # Uses both polarizations independently (strong precession-like polarization rotation)
        hp0, hx0 = _inspiral_plunge_raw(t, M_s, f_end, amp_scale, iota, phi0, phi_end, t_start, family="pn_imr")
        # Beat modulation + narrow Gaussian wavepacket bursts peaking at t_start - 25s and t_start - 48s
        # Note: use absolute seconds carefully relative to t_start and f_end
        T_char = max(1.0 / (2.0 * np.pi * f_end), 1.5)
        b1 = 1.8 * amp_scale * np.exp(-0.5 * ((t - (t_start - 18.0)) / (3.0 * T_char)) ** 2) * np.cos(2.0 * np.pi * 1.45 * f_end * (t - t_start) + 0.6)
        b2 = 1.4 * amp_scale * np.exp(-0.5 * ((t - (t_start - 42.0)) / (4.0 * T_char)) ** 2) * np.sin(2.0 * np.pi * 0.72 * f_end * (t - t_start) - 1.1)
        ecc_mod = 1.0 + 0.55 * np.sin(2.0 * np.pi * (0.28 * f_end) * (t - t_start) + 0.3) * np.exp(-0.5 * ((t - (t_start - 30.0)) / 35.0) ** 2)
        return hp0 * ecc_mod + b1, hx0 * ecc_mod + b2

    else:
        raise ValueError(f"Unknown pre-ringdown family={family}")


def build_imr_qnm_waveform(
    t: np.ndarray,
    modes: list[QNMMode],
    M_s: float,
    t_start: float,
    family: str = "pn_imr",
    continuity: str = "Cinf",
    collar_s: float | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Construct full IMR + exact-QNM waveform with controlled continuity at t_start.

    continuity in {"Cinf", "C0", "C1", "C2", "C3", "none"}:
      - "Cinf": smooth C^infty bump blend across [t_start - collar_s, t_start]
                (so for t >= t_start waveform is 100% EXACT QNM sum!)
      - "Ck":   Hermite collar matching derivatives 0..k at t_start (leaving jump in k+1!)
      - "none": raw jump discontinuity at t_start (for testing kink artifacts!)
    """
    t = np.asarray(t, dtype=float)
    f_ref = modes[0].f_hz
    amp_ref = modes[0].amp
    iota = modes[0].iota
    phi0 = modes[0].phi0
    phi_end = modes[0].phi

    if collar_s is None:
        # Smooth collar width: ~8M (or at least 0.6 periods, capped at 0.5*(t_start+...))
        collar_s = max(6.0 * M_s, 0.8 / f_ref)

    hp_rd, hx_rd = eval_qnm_sum(t, t_start, modes)

    def pre_p_fn(tv):
        p, _ = _inspiral_plunge_raw(tv, M_s, f_ref, amp_ref, iota, phi0, phi_end, t_start, family=family)
        return p

    def pre_x_fn(tv):
        _, x = _inspiral_plunge_raw(tv, M_s, f_ref, amp_ref, iota, phi0, phi_end, t_start, family=family)
        return x

    mask_pre = t < t_start
    hp = hp_rd.copy()
    hx = hx_rd.copy()
    if not np.any(mask_pre):
        return hp, hx

    tp = t[mask_pre]
    if continuity == "Cinf":
        # Smoothly blend from raw pre-ringdown to exact QNM continuation inside [t_start - collar_s, t_start]
        w = c_inf_bump((tp - (t_start - collar_s)) / collar_s)
        hp_pre, hx_pre = _inspiral_plunge_raw(tp, M_s, f_ref, amp_ref, iota, phi0, phi_end, t_start, family=family)
        hp[mask_pre] = (1.0 - w) * hp_pre + w * hp_rd[mask_pre]
        hx[mask_pre] = (1.0 - w) * hx_pre + w * hx_rd[mask_pre]
    elif continuity == "none":
        # Deliberate discontinuity (shift pre-ringdown phase by 0.6 rad so kink is visible)
        hp_pre, hx_pre = _inspiral_plunge_raw(tp, M_s, f_ref, amp_ref, iota, phi0, phi_end + 0.6, t_start, family=family)
        hp[mask_pre] = hp_pre
        hx[mask_pre] = hx_pre
    elif continuity in ("C0", "C1", "C2", "C3"):
        k = int(continuity[1])
        dp_rd, dx_rd = qnm_sum_derivs(modes, max_order=k)
        # Deliberately introduce slight phase/amp mismatch on pre-ringdown so derivative k+1 jumps genuinely!
        def pre_p_mis(tv):
            p, _ = _inspiral_plunge_raw(tv, M_s, f_ref * 0.92, amp_ref * 1.15, iota, phi0, phi_end + 0.35, t_start, family=family)
            return p
        def pre_x_mis(tv):
            _, x = _inspiral_plunge_raw(tv, M_s, f_ref * 0.92, amp_ref * 1.15, iota, phi0, phi_end + 0.35, t_start, family=family)
            return x
        hp[mask_pre] = _hermite_collar(tp, t_start, collar_s, pre_p_mis, dp_rd, k_cont=k)
        hx[mask_pre] = _hermite_collar(tp, t_start, collar_s, pre_x_mis, dx_rd, k_cont=k)
    else:
        raise ValueError(f"Unknown continuity={continuity}")
    return hp, hx


def build_pure_bob_waveform(t: np.ndarray, M_det_msun: float, q: float = 2.0,
                            chi1: float = 0.5, chi2: float = 0.5,
                            iota: float = np.pi / 3.0, phi0: float = 0.4,
                            A_scale: float = 1e-19, phi_seed: float = 0.7) -> tuple[np.ndarray, np.ndarray, float, float, float]:
    """Pure continuous BOB-like IMR waveform (NO manual stitching at t_start).

    Approaches exact Kerr (2,2,0) QNM asymptotically as t >> 0, with realistic
    early post-merger nonlinear amplitude/frequency evolution around t = 0..15M.
    Returns (hp, hx, f220, tau220, M_s).
    """
    modes, M_s, _ = make_benchmark_modes(M_det_msun, q, chi1, chi2, t_start_M=0.0,
                                         iota=iota, phi0=phi0, mode_set="220",
                                         A_scale=A_scale, phi_seed=phi_seed)
    f220, tau220 = modes[0].f_hz, modes[0].tau_s
    x = t / M_s
    tau_m = tau220 / M_s
    # sech((t - t_p)/tau220) has exact asymptotic decay 2*exp(-(t-t_p)/tau220)
    amp = 0.5 * A_scale * (1.0 / np.cosh(x / tau_m)) * (1.0 + 0.0)
    # Blend early inspiral smoothly far before merger (x < -30M)
    w_tail = 0.5 * (1.0 - np.tanh((x + 35.0) / 10.0))
    amp_tail = 0.5 * A_scale * 2.0 * np.exp(-35.0 / tau_m) * (1.0 + np.maximum(0.0, -x - 35.0) / 18.0) ** (-0.25)
    amp = (1.0 - w_tail) * amp + w_tail * amp_tail
    om_f = 2.0 * np.pi * f220
    om_i = 0.25 * om_f
    k = 0.5 * (om_f ** 4 - om_i ** 4)
    xmin = min(float(np.min(x)) - 5.0, -400.0)
    xmax = max(float(np.max(x)) + 5.0, 200.0)
    xg = np.linspace(xmin, xmax, 20001)
    om_g = (om_i ** 4 + k * (np.tanh((xg + 2.0) / tau_m) + 1.0)) ** 0.25
    dxg = xg[1] - xg[0]
    ph_g = np.concatenate([[0.0], np.cumsum(0.5 * (om_g[:-1] + om_g[1:])) * (dxg * M_s)])
    phase = np.interp(x, xg, ph_g) - np.interp(0.0, xg, ph_g) + phi_seed
    Pp, Px = mode_polarization_factors(2, 2, iota, phi0)
    h_lm = amp * np.exp(-1j * phase)
    return np.real(Pp * h_lm), np.real(Px * h_lm), f220, tau220, M_s
