"""Frequency-domain CBC waveforms (BNS TaylorF2 & BBH IMR-like) for 3G mock streams.

Conventions:
- Fourier transform: h~(f) = int h(t) exp(-2 pi i f t) dt.
- Source arrives at detector I at t_{c,I} = t_c + tau_I, so h~_I(f) includes
  exp(-2 pi i f (t_c + tau_I)).
- Parameters (9D non-spinning, well-scaled):
    theta = [ln_Mc_msun, eta, ln_dL_Gpc, cos_iota, tc, phi_c, psi, ra, sin_dec]
  where Mc is detector-frame chirp mass [Msun], dL is luminosity distance [Gpc],
  phi_c is GW coalescence phase [rad].
- Optional physical mismatch injections for waveform-systematics studies:
  (1) "hom": adds subdominant (3,3) and (2,1) harmonic modes.
  (2) "precess": adds 1.5PN/2PN spin-orbit/spin-spin + low-f beating modulation.
  (3) "tidal_pn": adds BNS tidal deformability (5PN Lambda_tilde) + 3.5PN vs 2.5PN error.
"""

from __future__ import annotations

import numpy as np
from gw3g_network import C_SI, GPC_SI, MTSUN_S, Detector

EULER_GAMMA = 0.5772156649015329
PARAM_NAMES = ["ln_Mc", "eta", "ln_dL", "cos_iota", "tc", "phi_c", "psi", "ra", "sin_dec"]


def _pn_phase_coeffs(eta: float, pn_order_x2: int = 7):
    """Return 3.5PN TaylorF2 phase coefficients c_k (up to order k/2 PN, k=pn_order_x2).

    Following Buonanno et al. (2009) PRD 80, 084043 Eq. (3.18) / Blanchet (2014).
    Psi_PN(f) = (3 / (128 eta v^5)) * sum_{k=0}^{pn_order_x2} (c_k + l_k ln(v)) v^k.
    """
    c = np.zeros(8, dtype=np.float64)
    l = np.zeros(8, dtype=np.float64)
    c[0] = 1.0
    if pn_order_x2 >= 2:
        c[2] = 3715.0 / 756.0 + 55.0 / 9.0 * eta
    if pn_order_x2 >= 3:
        c[3] = -16.0 * np.pi
    if pn_order_x2 >= 4:
        c[4] = 15293365.0 / 508032.0 + 27145.0 / 504.0 * eta + 3085.0 / 72.0 * eta**2
    if pn_order_x2 >= 5:
        c[5] = np.pi * (38645.0 / 756.0 - 65.0 / 9.0 * eta)
        l[5] = np.pi * (38645.0 / 756.0 - 65.0 / 9.0 * eta) * 3.0
        # Wait: standard convention is (1 + 3 ln(v/v_lso)) * (38645/756 - 65/9 eta) pi
        # Here the constant c[5] shifts only phi_c, l[5] carries the frequency dependence.
    if pn_order_x2 >= 6:
        c[6] = (
            11583231236531.0 / 4694215680.0
            - 640.0 / 3.0 * np.pi**2
            - 6848.0 / 21.0 * EULER_GAMMA
            - 6848.0 / 21.0 * np.log(4.0)
            + (-15737765635.0 / 3048192.0 + 2255.0 / 12.0 * np.pi**2) * eta
            + 76055.0 / 1728.0 * eta**2
            - 127825.0 / 1296.0 * eta**3
        )
        l[6] = -6848.0 / 21.0
    if pn_order_x2 >= 7:
        c[7] = np.pi * (
            77096675.0 / 254016.0
            + 378515.0 / 1512.0 * eta
            - 74045.0 / 756.0 * eta**2
        )
    return c, l


def _mass_params(ln_mc: float, eta: float):
    mc = np.exp(ln_mc)
    eta_c = np.clip(eta, 1e-4, 0.25)
    mtot = mc * (eta_c ** (-0.6))
    delta = np.sqrt(max(0.0, 1.0 - 4.0 * eta_c))
    return mc, eta_c, mtot, delta


def _bbh_phenom_freqs(mtot: float, eta: float):
    """Ajith+ (2008) non-spinning IMR transition frequencies [Hz] (detector frame)."""
    t_m = mtot * MTSUN_S
    f_merg = (0.29740 * eta**2 + 0.044810 * eta + 0.095560) / (np.pi * t_m)
    f_ring = (0.59411 * eta**2 + 0.089794 * eta + 0.19111) / (np.pi * t_m)
    sigma = (0.50801 * eta**2 + 0.077515 * eta + 0.022369) / (np.pi * t_m)
    f_cut = (0.84845 * eta**2 + 0.12848 * eta + 0.27299) / (np.pi * t_m)
    return f_merg, f_ring, sigma, f_cut


def t_of_f_leading(freqs: np.ndarray, ln_mc: float, tc: float) -> np.ndarray:
    """Leading-order Newtonian time-frequency track t(f) [s]."""
    mc_s = np.exp(ln_mc) * MTSUN_S
    return tc - (5.0 / 256.0) * (mc_s ** (-5.0 / 3.0)) * ((np.pi * freqs) ** (-8.0 / 3.0))


def intrinsic_h0(
    freqs: np.ndarray,
    ln_mc: float,
    eta: float,
    ln_dL: float,
    kind: str = "bbh",
    pn_order_x2: int = 7,
    lambda_tilde: float = 0.0,
    chi_eff: float = 0.0,
    precess_amp: float = 0.0,
    precess_phase_amp: float = 0.0,
    precess_freq: float = 12.0,
    precess_phi0: float = 0.0,
    taper_width: float = 0.03,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute intrinsic dominant-mode strain amplitude A0(f) and phase Psi(f).

    Such that:
      h_+ (f) = A0(f) * (1 + cos^2 iota) / 2 * exp(-i Psi(f))
      h_x (f) = A0(f) * cos iota             * exp(-i (Psi(f) + pi/2))
    Note: omits tc and phi_c (applied per detector for fast phase shifting).
    """
    mc, eta_c, mtot, _ = _mass_params(ln_mc, eta)
    mc_s = mc * MTSUN_S
    mtot_s = mtot * MTSUN_S
    dL_s = np.exp(ln_dL) * GPC_SI / C_SI  # luminosity distance in light-seconds

    v = np.cbrt(np.pi * mtot_s * freqs)
    # Leading Newtonian amplitude: sqrt(5/24) * pi^(-2/3) * (c/dL) * (G Mc/c^3)^(5/6) * f^(-7/6)
    amp_norm = np.sqrt(5.0 / 24.0) * (np.pi ** (-2.0 / 3.0)) * (mc_s ** (5.0 / 6.0)) / dL_s

    if kind == "bns":
        f_isco = 1.0 / (6.0**1.5 * np.pi * mtot_s)
        amp = amp_norm * (freqs ** (-7.0 / 6.0))
        # Smooth logistic taper near ISCO to avoid Gibbs ringing / nondifferentiability
        win = 0.5 * (1.0 - np.tanh((freqs - f_isco) / (taper_width * f_isco)))
        amp = amp * win
        f_merg = f_isco
    elif kind == "bbh":
        f_merg, f_ring, sigma, f_cut = _bbh_phenom_freqs(mtot, eta_c)
        # Smooth C^1-like blended Ajith+2008 IMR amplitude
        a_norm = amp_norm * (f_merg ** (-7.0 / 6.0))
        x = freqs / f_merg
        a_insp = x ** (-7.0 / 6.0)
        a_merg = x ** (-2.0 / 3.0)
        # Lorentzian normalized to match a_merg at f_ring
        w_l = (np.pi * sigma / 2.0) * ((f_ring / f_merg) ** (-2.0 / 3.0))
        a_ring = (w_l / (2.0 * np.pi)) * sigma / ((freqs - f_ring) ** 2 + 0.25 * sigma**2)
        s1 = 0.5 * (1.0 + np.tanh((freqs - f_merg) / (0.08 * f_merg)))
        s2 = 0.5 * (1.0 + np.tanh((freqs - f_ring) / (0.08 * f_ring)))
        s3 = 0.5 * (1.0 - np.tanh((freqs - f_cut) / (0.05 * f_cut)))
        amp = a_norm * ((1.0 - s1) * a_insp + s1 * ((1.0 - s2) * a_merg + s2 * a_ring)) * s3
    else:
        raise ValueError(f"Unknown waveform kind: {kind}")

    # Phase: 3.5PN TaylorF2 with smooth linear extrapolation above f_merg (BBH)
    c, l = _pn_phase_coeffs(eta_c, pn_order_x2=pn_order_x2)
    # Use clamped v for smooth C^1 continuation beyond merger for BBH
    v_eff = v if kind == "bns" else np.minimum(v, np.cbrt(np.pi * mtot_s * f_merg))
    log_v = np.log(v_eff)
    poly = np.zeros_like(v_eff)
    for k in range(8):
        if c[k] != 0.0 or l[k] != 0.0:
            poly += (c[k] + l[k] * log_v) * (v_eff ** k)
    if chi_eff != 0.0:
        # 1.5PN spin-orbit contribution (dominant aligned-spin phase term)
        beta_so = (113.0 / 3.0 - 76.0 / 3.0 * eta_c) * chi_eff
        poly += beta_so * (v_eff ** 3)
        # 2PN spin-spin leading self-spin approximation
        poly += (-50.0 * chi_eff**2) * (v_eff ** 4)
    if lambda_tilde != 0.0:
        # 5PN tidal phase (Flanagan & Hinderer 2008; Favata 2014)
        poly += (-19.5 * lambda_tilde) * (v_eff ** 10)

    pref = 3.0 / (128.0 * eta_c * (v_eff ** 5))
    psi_f = pref * poly - np.pi / 4.0

    if kind == "bbh":
        # Linear tangent continuation above f_merg for smooth ringdown phase
        v_m = np.cbrt(np.pi * mtot_s * f_merg)
        above = freqs > f_merg
        if np.any(above):
            dv = 1e-5 * v_m
            vp = v_m + dv
            pp = 0.0
            for k in range(8):
                if c[k] != 0.0 or l[k] != 0.0:
                    pp += (c[k] + l[k] * np.log(vp)) * (vp ** k)
            if chi_eff != 0.0:
                pp += ((113.0 / 3.0 - 76.0 / 3.0 * eta_c) * chi_eff) * vp**3 - 50.0 * chi_eff**2 * vp**4
            if lambda_tilde != 0.0:
                pp += (-19.5 * lambda_tilde) * vp**10
            psi_p = (3.0 / (128.0 * eta_c * vp**5)) * pp - np.pi / 4.0
            pm = 0.0
            for k in range(8):
                if c[k] != 0.0 or l[k] != 0.0:
                    pm += (c[k] + l[k] * np.log(v_m)) * (v_m ** k)
            if chi_eff != 0.0:
                pm += ((113.0 / 3.0 - 76.0 / 3.0 * eta_c) * chi_eff) * v_m**3 - 50.0 * chi_eff**2 * v_m**4
            if lambda_tilde != 0.0:
                pm += (-19.5 * lambda_tilde) * v_m**10
            psi_m = (3.0 / (128.0 * eta_c * v_m**5)) * pm - np.pi / 4.0
            dpsi_df = ((psi_p - psi_m) / dv) * (v_m / (3.0 * f_merg))
            psi_f = np.where(above, psi_m + dpsi_df * (freqs - f_merg), psi_f)

    # Optional low-frequency precession-like beating modulation (models missing precession physics)
    if precess_amp != 0.0 or precess_phase_amp != 0.0:
        # Slow oscillation in v^-1 (mimics spin-precession cycles strongest at low f)
        arg = 2.0 * np.pi * precess_freq * (np.maximum(freqs, 1.0) / 10.0) ** (-2.0 / 3.0) + precess_phi0
        amp = amp * (1.0 + precess_amp * np.cos(arg))
        psi_f = psi_f + precess_phase_amp * np.sin(arg)

    return amp, psi_f


def higher_mode_h0(
    freqs: np.ndarray,
    ln_mc: float,
    eta: float,
    ln_dL: float,
    cos_iota: float,
    mode: tuple[int, int] = (3, 3),
    kind: str = "bbh",
    pn_order_x2: int = 7,
    chi_eff: float = 0.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Subdominant (3,3) or (2,1) harmonic plus/cross frequency-domain amplitudes.

    Uses leading PN amplitude ratio relative to (2,2) (Arun+ 2004; Blanchet 2014)
    and harmonic SPA phase Psi_{lm}(f) = (m/2) Psi_PN(2f/m) - pi/4 + phi_lm^0.
    Returns (hp_lm, hx_lm) excluding tc, phi_c (note: includes -m/2 * phi_c factor
    when caller multiplies by exp(i * (m/2) * phi_c)).
    """
    ell, m = mode
    _, eta_c, mtot, delta = _mass_params(ln_mc, eta)
    if delta < 1e-6:
        z = np.zeros_like(freqs, dtype=np.complex128)
        return z, z
    f_map = (2.0 / m) * freqs
    amp_base, psi_base = intrinsic_h0(
        f_map, ln_mc, eta, ln_dL, kind=kind, pn_order_x2=pn_order_x2, chi_eff=chi_eff
    )
    mtot_s = mtot * MTSUN_S
    v_map = np.cbrt(np.pi * mtot_s * f_map)
    si = np.sqrt(max(0.0, 1.0 - cos_iota**2))
    ci = cos_iota
    # Phase mapping for SPA harmonic mode
    psi_lm = (0.5 * m) * (psi_base + np.pi / 4.0) - np.pi / 4.0
    if mode == (3, 3):
        # Amplitude scaling: ~ (3/4) sqrt(5/7) * delta * v * sqrt(2/m) (from df/df_22)
        ratio = 0.75 * np.sqrt(5.0 / 7.0) * delta * v_map * np.sqrt(2.0 / 3.0)
        hp = amp_base * ratio * si * 0.5 * (1.0 + ci**2) * np.exp(-1j * (psi_lm + np.pi / 2.0))
        hx = amp_base * ratio * si * ci * np.exp(-1j * (psi_lm + np.pi))
    elif mode == (2, 1):
        # Leading (2,1) PN ratio ~ (1/3) * delta * v * sin(iota)
        ratio = (1.0 / 3.0) * delta * v_map * np.sqrt(2.0)
        hp = amp_base * ratio * si * 0.5 * (1.0 + ci**2) * np.exp(-1j * (psi_lm - np.pi / 2.0))
        hx = amp_base * ratio * si * ci * np.exp(-1j * psi_lm)
    else:
        raise ValueError(f"Unsupported higher mode: {mode}")
    return hp, hx


def network_waveform(
    dets: list[Detector],
    freqs: np.ndarray,
    theta: np.ndarray,
    kind: str = "bbh",
    pn_order_x2: int = 7,
    lambda_tilde: float = 0.0,
    chi_eff: float = 0.0,
    include_hom: bool = False,
    precess_amp: float = 0.0,
    precess_phase_amp: float = 0.0,
    precess_freq: float = 12.0,
    precess_phi0: float = 0.0,
) -> np.ndarray:
    """Return complex strain array of shape (D, N_f) across detector network."""
    ln_mc, eta, ln_dL, cos_iota, tc, phi_c, psi, ra, sin_dec = theta
    dec = float(np.arcsin(np.clip(sin_dec, -1.0, 1.0)))
    ci = float(np.clip(cos_iota, -1.0, 1.0))

    amp, psi_f = intrinsic_h0(
        freqs,
        ln_mc,
        eta,
        ln_dL,
        kind=kind,
        pn_order_x2=pn_order_x2,
        lambda_tilde=lambda_tilde,
        chi_eff=chi_eff,
        precess_amp=precess_amp,
        precess_phase_amp=precess_phase_amp,
        precess_freq=precess_freq,
        precess_phi0=precess_phi0,
    )
    e_base = np.exp(-1j * (psi_f - phi_c))
    hp = amp * 0.5 * (1.0 + ci**2) * e_base
    hx = amp * ci * (-1j * e_base)  # exp(-i (psi + pi/2))

    if include_hom and kind == "bbh":
        for ell, m in [(3, 3), (2, 1)]:
            hp_lm, hx_lm = higher_mode_h0(
                freqs, ln_mc, eta, ln_dL, ci, mode=(ell, m), kind=kind,
                pn_order_x2=pn_order_x2, chi_eff=chi_eff
            )
            ph_c = np.exp(1j * 0.5 * m * phi_c)
            hp = hp + hp_lm * ph_c
            hx = hx + hx_lm * ph_c

    out = np.empty((len(dets), len(freqs)), dtype=np.complex128)
    for i, det in enumerate(dets):
        fp, fx, tau = det.response_and_delay(ra, dec, psi)
        t_phase = np.exp(-2.0j * np.pi * freqs * (tc + tau))
        out[i] = (fp * hp + fx * hx) * t_phase
    return out


def network_jacobian(
    dets: list[Detector],
    freqs: np.ndarray,
    theta: np.ndarray,
    kind: str = "bbh",
    pn_order_x2: int = 7,
    h0: np.ndarray | None = None,
) -> np.ndarray:
    """Compute shape (9, D, N_f) complex derivatives dh/dtheta for base template.

    Uses exact analytic derivatives for (ln_dL, tc) and accurate central
    finite differences for the remaining 7 parameters.
    """
    if h0 is None:
        h0 = network_waveform(dets, freqs, theta, kind=kind, pn_order_x2=pn_order_x2)
    jac = np.empty((9, len(dets), len(freqs)), dtype=np.complex128)
    # Step sizes tuned for float64 accuracy on 3G frequencies/masses
    steps = {
        0: 1e-6,   # ln_Mc
        1: 1e-5,   # eta
        3: 1e-5,   # cos_iota
        5: 1e-5,   # phi_c
        6: 1e-5,   # psi
        7: 1e-5,   # ra
        8: 1e-5,   # sin_dec
    }
    # Analytic: ln_dL (idx 2), tc (idx 4), phi_c (idx 5)
    jac[2] = -h0
    jac[4] = (-2.0j * np.pi * freqs)[None, :] * h0
    jac[5] = 1j * h0  # exact for dominant (2,2) mode with exp(+i phi_c)

    for idx in [0, 1, 3, 6, 7, 8]:
        eps = steps[idx]
        tp = theta.copy()
        tm = theta.copy()
        tp[idx] += eps
        tm[idx] -= eps
        # Guard boundaries for eta, cos_iota, sin_dec
        if idx == 1:
            if tp[idx] > 0.24999:
                hm = network_waveform(dets, freqs, tm, kind=kind, pn_order_x2=pn_order_x2)
                jac[idx] = (h0 - hm) / eps
                continue
            if tm[idx] < 0.05:
                hp = network_waveform(dets, freqs, tp, kind=kind, pn_order_x2=pn_order_x2)
                jac[idx] = (hp - h0) / eps
                continue
        if idx in (3, 8):
            if tp[idx] > 0.99999:
                hm = network_waveform(dets, freqs, tm, kind=kind, pn_order_x2=pn_order_x2)
                jac[idx] = (h0 - hm) / eps
                continue
            if tm[idx] < -0.99999:
                hp = network_waveform(dets, freqs, tp, kind=kind, pn_order_x2=pn_order_x2)
                jac[idx] = (hp - h0) / eps
                continue
        hp = network_waveform(dets, freqs, tp, kind=kind, pn_order_x2=pn_order_x2)
        hm = network_waveform(dets, freqs, tm, kind=kind, pn_order_x2=pn_order_x2)
        jac[idx] = (hp - hm) / (2.0 * eps)
    return jac


def extended_sys_basis(
    dets: list[Detector],
    freqs: np.ndarray,
    theta: np.ndarray,
    kind: str = "bbh",
    pn_order_x2: int = 7,
    spline_order: int = 4,
    include_hom_basis: bool = False,
    include_pn_basis: bool = False,
    low_f_focus: float | None = None,
    h0: np.ndarray | None = None,
) -> np.ndarray:
    """Build blind waveform-systematic augmentation basis U_a of shape (r, D, N_f).

    Combines:
    - Smooth log-frequency Chebyshev phase+amplitude modes {T_m(x) h_0, i T_m(x) h_0}
      for m = 1..spline_order (captures unmodeled PN, tidal, and precession beating).
      Notice m=0 (constant amp/phase) is already in span(J_a) via (ln_dL, phi_c).
    - Optional linearized (3,3) and (2,1) harmonic detector-frame polarization basis
      (4 real vectors per mode: F_+ h_lm, F_x h_lm, and their pi/2 quadratures).
    - Optional high-order PN / tidal phase basis {i v^{k-5} h_0} for k in (6, 7, 10)
      (3PN, 3.5PN, 5PN tidal deformability; blind to actual parameter values).
    """
    if h0 is None:
        h0 = network_waveform(dets, freqs, theta, kind=kind, pn_order_x2=pn_order_x2)
    vecs = []
    if spline_order > 0:
        if low_f_focus is not None:
            # Map [f_min, low_f_focus] smoothly across [-1, 1] with decay above low_f_focus
            lf = np.log(freqs)
            lf0, lf1 = np.log(freqs[0]), np.log(low_f_focus)
            x = np.clip(2.0 * (lf - lf0) / max(lf1 - lf0, 1e-6) - 1.0, -1.0, 1.0)
            env = 0.5 * (1.0 - np.tanh((freqs - low_f_focus) / (0.20 * low_f_focus)))
        else:
            lf = np.log(freqs)
            x = 2.0 * (lf - lf[0]) / max(lf[-1] - lf[0], 1e-6) - 1.0
            env = np.ones_like(freqs)
        # Chebyshev polynomials T_m(x), m = 1..spline_order (both amp and phase!)
        t_prev = np.ones_like(x)
        t_curr = x.copy()
        for m in range(1, spline_order + 1):
            poly = t_curr if m == 1 else (2.0 * x * t_curr - t_prev)
            if m >= 2:
                t_prev, t_curr = t_curr, poly
            bmod = poly * env
            vecs.append(bmod[None, :] * h0)
            vecs.append((1j * bmod)[None, :] * h0)

    if include_pn_basis:
        ln_mc, eta, _, _, _, _, _, _, _ = theta
        _, _, mtot, _ = _mass_params(ln_mc, eta)
        v = np.cbrt(np.pi * mtot * MTSUN_S * freqs)
        for k in (6, 7, 10):
            # Linearized phase perturbations delta_Psi ~ v^{k-5} (3PN, 3.5PN, 5PN tidal)
            vk = v ** (k - 5)
            # Normalize for numerical conditioning
            vk = vk / max(float(np.max(vk)), 1e-30)
            vecs.append((1j * vk)[None, :] * h0)

    if include_hom_basis and kind == "bbh":
        ln_mc, eta, ln_dL, cos_iota, tc, phi_c, psi, ra, sin_dec = theta
        dec = float(np.arcsin(np.clip(sin_dec, -1.0, 1.0)))
        # Polarisation-agnostic detector-frame unit templates for (3,3) and (2,1)
        for ell, m in [(3, 3), (2, 1)]:
            f_map = (2.0 / m) * freqs
            amp_b, psi_b = intrinsic_h0(f_map, ln_mc, eta, ln_dL, kind=kind, pn_order_x2=pn_order_x2)
            psi_lm = (0.5 * m) * (psi_b + np.pi / 4.0) - np.pi / 4.0 - 0.5 * m * phi_c
            _, _, mtot, _ = _mass_params(ln_mc, eta)
            v_map = np.cbrt(np.pi * mtot * MTSUN_S * f_map)
            h_lm = amp_b * v_map * np.exp(-1j * psi_lm)
            vp = np.empty((len(dets), len(freqs)), dtype=np.complex128)
            vx = np.empty((len(dets), len(freqs)), dtype=np.complex128)
            for i, det in enumerate(dets):
                fp, fx, tau = det.response_and_delay(ra, dec, psi)
                tp = np.exp(-2.0j * np.pi * freqs * (tc + tau))
                vp[i] = fp * h_lm * tp
                vx[i] = fx * h_lm * tp
            vecs.extend([vp, 1j * vp, vx, 1j * vx])

    if not vecs:
        return np.zeros((0, len(dets), len(freqs)), dtype=np.complex128)
    return np.stack(vecs, axis=0)
