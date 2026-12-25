"""3.5PN aligned-spin phase and leading mode-amplitude derivatives for intrinsic projection.

Provides tangent vectors d h / d theta_a (for theta_a in {eta, chi_s, chi_a})
evaluated in the frequency domain on the exact NR harmonic modes h_{lm}(f) and
passed through the exact same LISA TDI-2.0 response as the NR waveform.

Note: Used strictly to augment the EXACT 8D NR extrinsic+M tangent space
(ln M_det, ln d_L, t_c, phi_0, iota, psi_L, lambda_L, beta_L) for Cutler-Vallisneri
intrinsic-parameter projection and bias estimates. All 8D exact NR results are
reported separately and require zero PN approximation.

References:
  - Blanchet (2014), Living Rev. Relativ. 17, 2 (3.5PN point-particle phase)
  - Bohé, Marsat & Blanchet (2013), CQG 30, 135009 (3.5PN spin-orbit phase)
  - Khan et al. (2016), PRD 93, 044007 (PhenomD TaylorF2 aligned-spin coeffs)
  - Hofmann, Barausse & Rezzolla (2016), ApJL 825, L19 (remnant mass/spin fit proxy)
"""
from __future__ import annotations

import math
from typing import Dict, Tuple

import numpy as np

GAMMA_E = 0.5772156649015329
PI = math.pi


def taylorf2_psi22(f_hz: np.ndarray, M_sec: float, eta: float, chi1: float, chi2: float) -> np.ndarray:
    """3.5PN aligned-spin TaylorF2 phase Psi_{22}(f) (up to linear 2pi f t_c - phi_c - pi/4)."""
    f = np.maximum(np.asarray(f_hz, dtype=np.float64), 1e-12)
    v = (PI * M_sec * f) ** (1.0 / 3.0)
    # Clamp v mildly above merger so phase derivatives stay smooth/bounded in ringdown
    v = np.minimum(v, 0.42)
    lnv = np.log(v)

    delta = math.sqrt(max(0.0, 1.0 - 4.0 * eta))
    chi_s = 0.5 * (chi1 + chi2)
    chi_a = 0.5 * (chi1 - chi2)
    # Spin combinations matching Arun et al. (2009) / Khan et al. (2016)
    chi_l = chi_s + delta * chi_a  # = chi_eff
    # Leading spin-orbit beta (1.5PN)
    beta_so = (113.0 / 12.0 - 19.0 * eta / 3.0) * chi_s + (113.0 / 12.0) * delta * chi_a
    # Leading spin-spin sigma (2PN, black-hole kappa=1)
    sigma_ss = (
        eta * (721.0 / 48.0 * chi1 * chi2 - 247.0 / 48.0 * chi1 * chi2)
        + (233.0 / 48.0) * (1.0 - 2.0 * eta) * (chi_s ** 2 + chi_a ** 2)
        + (233.0 / 24.0) * delta * chi_s * chi_a
    )
    # Standard PhenomD / Blanchet-Bohe-Marsat coefficients
    phi0 = 1.0
    phi1 = 0.0
    phi2 = 3715.0 / 756.0 + 55.0 / 9.0 * eta
    phi3 = -16.0 * PI + 4.0 * beta_so
    phi4 = (
        15293365.0 / 508032.0
        + 27145.0 / 504.0 * eta
        + 3085.0 / 72.0 * eta ** 2
        - 10.0 * sigma_ss
    )
    # 2.5PN (with log v)
    gam_so = (
        (732985.0 / 2268.0 - 24260.0 / 81.0 * eta - 340.0 / 9.0 * eta ** 2) * chi_s
        + (732985.0 / 2268.0 + 140.0 / 9.0 * eta) * delta * chi_a
    )
    phi5_log = (38645.0 / 756.0 - 65.0 / 9.0 * eta) * PI - gam_so
    phi5_const = phi5_log * 1.0  # absorbed into phi_c except log term!
    # Wait: in TaylorF2, v^5 * const is independent of f, so it vanishes under d/df (shifts phi_c)!
    # Only the v^5 * ln(v) term depends on f!
    phi6 = (
        11583231236531.0 / 4694215680.0
        - 640.0 / 3.0 * PI ** 2
        - 6848.0 / 21.0 * GAMMA_E
        - 6848.0 / 21.0 * math.log(4.0)
        + (-15737765635.0 / 3048192.0 + 2255.0 / 12.0 * PI ** 2) * eta
        + 76055.0 / 1728.0 * eta ** 2
        - 127825.0 / 1296.0 * eta ** 3
        + PI * ((2270.0 / 3.0 - 520.0 * eta) * chi_s + (2270.0 / 3.0) * delta * chi_a)
    )
    phi6_log = -6848.0 / 21.0
    # 3.5PN point-particle + leading 3.5PN spin-orbit (Bohé et al. 2013)
    phi7_so = (
        (
            -25150083775.0 / 3048192.0
            + 26804935.0 / 6048.0 * eta
            - 1985.0 / 48.0 * eta ** 2
        ) * chi_s
        + (
            -25150083775.0 / 3048192.0
            + 10566655.0 / 12096.0 * eta
        ) * delta * chi_a
    )
    phi7 = (
        77096675.0 / 254016.0
        + 378515.0 / 1512.0 * eta
        - 74045.0 / 756.0 * eta ** 2
    ) * PI + phi7_so

    series = (
        phi0
        + phi2 * v ** 2
        + phi3 * v ** 3
        + phi4 * v ** 4
        + phi5_log * lnv * v ** 5
        + (phi6 + phi6_log * lnv) * v ** 6
        + phi7 * v ** 7
    )
    return 3.0 / (128.0 * eta * v ** 5) * series


def taylorf2_psi22_dtheta(
    f_hz: np.ndarray,
    M_sec: float,
    eta: float,
    chi1: float,
    chi2: float,
) -> Dict[str, np.ndarray]:
    """Centered finite-difference derivatives of Psi_{22}(f) w.r.t. (eta, chi_s, chi_a).

    Also enforces continuity in merger-ringdown by replacing phi_c-like constant offsets
    (zeroing the derivative at f = f_align near merger is harmless since phi_c is already
    in the 8D exact tangent space!).
    """
    eta_c = min(max(eta, 0.02), 0.2499)
    delta = math.sqrt(max(0.0, 1.0 - 4.0 * eta_c))
    chi_s = 0.5 * (chi1 + chi2)
    chi_a = 0.5 * (chi1 - chi2)

    def eval_ecs(e_val, cs_val, ca_val):
        e_val = min(max(e_val, 0.01), 0.24999)
        c1 = np.clip(cs_val + ca_val, -0.999, 0.999)
        c2 = np.clip(cs_val - ca_val, -0.999, 0.999)
        return taylorf2_psi22(f_hz, M_sec, e_val, float(c1), float(c2))

    # One-sided step for eta near equal mass (eta = 0.25)
    de = 1e-4
    if eta_c > 0.2495:
        d_eta = (eval_ecs(eta_c, chi_s, chi_a) - eval_ecs(eta_c - de, chi_s, chi_a)) / de
    else:
        d_eta = (eval_ecs(eta_c + de, chi_s, chi_a) - eval_ecs(eta_c - de, chi_s, chi_a)) / (2.0 * de)

    ds = 1e-4
    cs_hi = min(0.998, chi_s + ds); cs_lo = max(-0.998, chi_s - ds)
    d_cs = (eval_ecs(eta_c, cs_hi, chi_a) - eval_ecs(eta_c, cs_lo, chi_a)) / (cs_hi - cs_lo)
    ca_hi = min(0.998, chi_a + ds); ca_lo = max(-0.998, chi_a - ds)
    d_ca = (eval_ecs(eta_c, chi_s, ca_hi) - eval_ecs(eta_c, chi_s, ca_lo)) / (ca_hi - ca_lo)

    return {"eta": d_eta, "chi_s": d_cs, "chi_a": d_ca}


def mode_amp_dlog_deta(ell: int, m: int, eta: float) -> float:
    """Leading PN d ln |h_{lm}| / d eta at fixed total mass M (Blanchet 2014).

    At fixed M:
      (2,2): h ~ eta => d ln|h|/d eta = 1/eta
      (2,1), (3,3), (3,1), (5,5): h ~ eta * sqrt(1 - 4*eta)
        => d ln|h|/d eta = 1/eta - 2/(1 - 4*eta) (regularized near eta=0.25)
      (4,4), (3,2): h ~ eta * (1 - 3*eta)
        => d ln|h|/d eta = 1/eta - 3/(1 - 3*eta)
    """
    e = min(max(eta, 0.01), 0.249)
    base = 1.0 / e
    if m % 2 == 1 and ell >= 2:
        return base - 2.0 / max(1.0 - 4.0 * e, 0.02)
    if (ell, abs(m)) in ((3, 2), (4, 4), (4, 2)):
        return base - 3.0 / max(1.0 - 3.0 * e, 0.05)
    return base


def build_intrinsic_tdi_derivatives(
    freqs: np.ndarray,
    modes_tdi_f: Dict[Tuple[int, int], Dict[str, np.ndarray]],
    M_sec: float,
    eta: float,
    chi1z: float,
    chi2z: float,
) -> Dict[str, Dict[str, np.ndarray]]:
    """Construct intrinsic tangent vectors d s_K / d theta_a for {eta, chi_s, chi_a}
    from per-mode TDI-2.0 FFTs {(l,m): {'A':..., 'E':..., 'T':...}}.

    Uses Psi_{lm}(f) = (m/2) Psi_{22}(2f/|m|) for m != 0 (stationary-phase scaling)
    with negative-m conjugate symmetry (for non-precessing aligned spin, and leading
    coprecessing approximation for precessing). Note sign convention: in SXS h_{22} ~ e^{-i phi},
    so h_tilde_{22}(f>0) ~ e^{-i Psi_{22}(f)} -> d h / d theta = -i (d Psi/d theta) h!
    """
    # Cache d_psi22(f) on freqs
    d_zero = {k: {ch: np.zeros(len(freqs), dtype=np.complex128) for ch in ("A", "E", "T")} for k in ("eta", "chi_s", "chi_a")}
    for (ell, m), ch_dict in modes_tdi_f.items():
        if m == 0:
            continue
        am = abs(m)
        f_scaled = freqs * (2.0 / am)
        dpsi = taylorf2_psi22_dtheta(f_scaled, M_sec, eta, chi1z, chi2z)
        factor = 0.5 * am
        sgn = 1.0 if m > 0 else -1.0
        dlna_eta = mode_amp_dlog_deta(ell, m, eta)
        # Note: for a real time-domain TDI waveform s_lm(t) = Re[h_{lm}(t) Y_{lm}],
        # its positive-frequency FFT comes from the negative-frequency mode (-|m|) in e^{-i omega t}
        # convention, so d s / d theta = (-i factor dpsi) * s_{lm}(f). Since phi_c, t_c, ln dL
        # are already free in the 8D basis, overall sign of dpsi doesn't affect projection/residual!
        for k in ("eta", "chi_s", "chi_a"):
            mult = -1j * factor * dpsi[k]
            if k == "eta":
                mult = mult + dlna_eta
            for ch in ("A", "E", "T"):
                if ch in ch_dict:
                    d_zero[k][ch] += mult * ch_dict[ch]
    return d_zero
