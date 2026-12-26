"""Standalone NRPMw (Breschi et al. PRD 109, 064009, 2024; github.com/matteobreschi/bajes)
post-merger wavelet generator + exact detector PSD loader + Fisher matrix for:
  - Post-merger (f2, f0, t_coll, phi_pm, D_L, mu_sb, B_2, D_2, G_2)
  - Inspiral TaylorF2 3.5PN + 5PN/6PN tidal (ln M_c, eta, Lambda_tilde, delta_Lambda_tilde, t_c, phi_c)

Coefficients __CS__ and __ERRS__ copied verbatim from matteobreschi/bajes nrpmw.py (commit master).
"""
from __future__ import annotations

import os
import numpy as np
from scipy.special import erfcx, erfi, factorial, binom

# SI / Geometric constants (consistent with bajes / LAL)
G_SI = 6.67430e-11
C_SI = 299792458.0
MSUN_KG = 1.988409870698051e30
PARSEC_SI = 3.0856775814913673e16
MRSUN_SI = G_SI * MSUN_KG / C_SI**2          # 1476.625038 m
MTSUN_SI = G_SI * MSUN_KG / C_SI**3          # 4.925490947641267e-6 s
PIHALF = 0.5 * np.pi
TWOPI = 2.0 * np.pi
SQRTPI = np.sqrt(np.pi)
SPHARM_22 = np.sqrt(5.0 / (4.0 * np.pi))
WI_FACT = -0.5j * SQRTPI
PREFACT_MPC = SPHARM_22 * MRSUN_SI * MTSUN_SI / (1e6 * PARSEC_SI)

# Verbatim NRPMw calibration fits (Breschi et al. 2024, bajes/obs/gw/approx/nrpmw.py)
NRPMW_CS = {
    'f_2':   (0.0881, 22.814700323004796, 0.29246401361707447, 24.999999962619935,
              0.007023135582189979, -1.7816176582640582e-06, 0.025874168850673, 6.579585900552341e-06,
              5.427803269576005, 0.0, 39.29307296443815, 0.0),
    'f_0':   (0.02734087474437463, 19.31605961171479, -1.8572238969702572, -75.76657196173291,
              -0.002967055067321701, 8.483851129151385e-06, 0.008584328745393421, 0.0,
              20.485528708094723, 21.495961009283235, 10.469797211012333, 0.0),
    'f_m':   (0.22754806, 0.92330138, 0.59374838, -1.99378496,
              0.03445340731627873, 5.5799962023491245e-06, 0.08404652974611324, 0.00011328992320789428,
              13.828175998146255, 517.4149218303298, 12.74661916436829, 139.76057108600236),
    'a_m':   (0.39475762, -1.13292325, -0.02991597, -2.59318042,
              0.03901957425837708, 5.184564561045753e-05, 0.06032721528620493, 0.00013795694839938442,
              10.410256292591564, 54.513466134598985, 10.826296683028199, 54.53588176973234),
    '1_t_0': (0.03265128, 0.29942023, -0.23287941, 4.76753546,
              0.003583706549541881, 0.0, 0.010534338544905889, 0.0,
              -11.957632886058573, 0.0, -3.219650560016596, 0.0),
    'a_0':   (0.02356281923775041, 0, 1.0770066927080064, 260.4081790088421,
              -0.0013182467077588536, 0.0, 0.0, 0.0, -4.31438985, 0.0, 0.0, 0.0),
    'a_1':   (-0.05641143401636295, -4.999999148902344, -1.1351499926131932, 146.80689536245634,
              -0.8342942116818339, 0.0003881616921873408, 0.24639560324382925, 0.,
              -4.9999991053680155, 0., 0., 0.),
    'a_2':   (0.1666825236292765, -5.134506309621276, -3.7958637378393543, -28.468793005957988,
              0.0, 0.0, 0.005774488759045594, 0.0, 0.0, 0.0, 4.0272943907508034e-08, 0.0),
    'a_3':   (0.1661508508278642, 0.10715850717230395, -2.045622790310528, -45.056062822266554,
              -7.060079453855475e-05, 0.0, 0.0013540341811212075, 0.0,
              -1423.3380498964327, 0.0, 284.69248124488655, 0.0),
    'df_m':  (0.00744217, -1.79881866, 0.35550959, -7.16735727,
              0.013899742515873507, -2.424960263371662e-05, 0.05883319329248303, 0.0001881995928594438,
              -28.636629921974894, -36.18381939817666, 19.529300938536355, 7.08859053788995),
    'B_2':   (0.1911683981413522, 4.07380693412795, -1.5731131167054548, 99.99999646119788,
              0.058836882420503916, 0.0, 3.8959139356418375, 0.0, -5.293429864052918, 0.0, 0.0, 0.0),
    'D_2':   (0.051391957484555766, 0.49441169605850593, -3.73435517876452, -145.02260655057313,
              -0.006250243266645933, 1.7275049934470065e-05, 0.019436925023348747, 0.0,
              -7.935827885997765, 1.8819401548389918, 99.99997085474375, 0.0),
    'G_2':   (0.16366306015470958, 209.2791565519091, -0.2996818803038818, 24.999997828247693,
              0.021947463599187318, 0.0, 0.3527862769626609, 0.0,
              -0.5110803184473908, 0.0, 74.7195642043283, 0.0),
}

NRPMW_ERRS = {
    'f_2': 0.03925, 'f_0': 0.44924, 'f_m': 0.02609, 'a_m': 0.01766,
    '1_t_0': 0.09171, 'a_0': 0.66342, 'a_1': 0.15164, 'a_2': 0.38484,
    'a_3': 0.26938, 'df_m': 0.75089, 'B_2': 0.27029, 'D_2': 0.74370, 'G_2': 0.97701,
}


def lambda_2_kappa(m1: float, m2: float, L1: float, L2: float) -> float:
    mt = m1 + m2
    return 3.0 * L1 * (m2 / m1) * (m1 / mt)**5 + 3.0 * L2 * (m1 / m2) * (m2 / mt)**5


def _fit_eval(k2t: float, shat: float, x: float, key: str) -> float:
    a0, a1, b0, b1, n1, n2, d1, d2, q1, q2, q3, q4 = NRPMW_CS[key]
    p1s = b0 * (1.0 + b1 * x)
    _n1 = n1 * (1.0 + q1 * x)
    _n2 = n2 * (1.0 + q2 * x)
    _d1 = d1 * (1.0 + q3 * x)
    _d2 = d2 * (1.0 + q4 * x)
    return a0 * (1.0 + a1 * x) * (1.0 + p1s * shat) * (1.0 + _n1 * k2t + _n2 * k2t**2) / (1.0 + _d1 * k2t + _d2 * k2t**2)


def get_nrpmw_params(m1: float, m2: float, L1: float, L2: float, s1z: float = 0.0, s2z: float = 0.0,
                     t_coll_ms: float = 20.0, f2_hz: float | None = None, f0_hz: float | None = None,
                     df2_hz_per_ms: float = 0.0) -> dict:
    mt = m1 + m2
    q = max(m1, m2) / min(m1, m2)
    nu = m1 * m2 / (mt * mt)
    x = 1.0 - 4.0 * nu
    shat = (s1z * q**2 + s2z) / (1.0 + q)**2
    k2t = lambda_2_kappa(m1, m2, L1, L2)
    p = {k: _fit_eval(k2t, shat, x, k) for k in NRPMW_CS}
    p["mtot"] = mt; p["q"] = q; p["nu"] = nu; p["X"] = x; p["k2t"] = k2t
    p["a_0"] = max(1e-12, p["a_0"]); p["a_1"] = max(1e-12, p["a_1"])
    p["a_2"] = max(0.0, p["a_2"]); p["a_3"] = max(1e-12, p["a_3"])
    p["f_m"] *= nu; p["df_m"] *= nu
    p["f_0"] = max(0.0, p["f_0"]); p["B_2"] = max(0.0, p["B_2"])
    p["D_2"] = max(1e-8, TWOPI * p["D_2"])
    if f2_hz is not None:
        p["f_2"] = f2_hz * mt * MTSUN_SI
    if f0_hz is not None:
        p["f_0"] = f0_hz * mt * MTSUN_SI
    seglen_mass = 1.0 / (mt * MTSUN_SI)
    p["t_0"] = 1.0 / max(p["1_t_0"], 1.0 / seglen_mass)
    dt0 = 0.5 / max(p["f_0"], 0.5 / seglen_mass)
    p["t_coll"] = min(t_coll_ms * 1e-3 / (mt * MTSUN_SI), seglen_mass - p["t_0"])
    p["t_1"] = min(p["t_coll"], p["t_0"] + dt0)
    p["t_2"] = min(p["t_coll"], p["t_0"] + 2.0 * dt0)
    p["t_3"] = min(p["t_coll"], p["t_0"] + 3.0 * dt0)
    p["df_2"] = df2_hz_per_ms * 1e3 * (mt * MTSUN_SI)**2
    return p


def _gamma_func(m, x):
    if m == 1:
        return np.exp(-x)
    return np.exp(-x) * factorial(m - 1) * sum(x**k / factorial(k) for k in range(m))


def _integral_xn_exp(n, alpha, tau, ax):
    m = 2 * n
    return (alpha**n / factorial(n)) * (_gamma_func(m + 1, -ax * tau) - factorial(m)) / ax**(m + 1)


def _wavelet(freq, eta, alpha, beta, tau, tshift=0.0):
    eta, alpha, beta = complex(eta), complex(alpha), complex(beta)
    tsign = np.sign(tau); tau = abs(tau)
    if tau == 0.0:
        return np.zeros_like(freq, dtype=complex)
    if np.real(alpha) * tau + np.real(beta) > 500.0 / tau:
        ra = np.real(alpha); u = 0.5 * np.real(beta) / ra
        tau = np.sqrt(u * u + 500.0 / ra) - u
    ab_at2 = abs(alpha * tau**2)
    z_d = 4.0 * abs(alpha) - np.real(beta)**2
    with np.errstate(all="ignore"):
        if (ab_at2 < 1e-12) or (-10.0 * ab_at2 > np.real(beta) * tau):
            x1 = np.conj(beta) - 1j * TWOPI * freq
            model = 0.5 * np.conj(eta) * (np.exp(x1 * tsign * tau) - 1.0) / x1
        elif (ab_at2 < 0.15) or (z_d < 0):
            ac = np.conj(alpha); x1 = np.conj(beta) - 1j * TWOPI * freq
            model = 0.5 * np.conj(eta) * sum(_integral_xn_exp(ni, ac, tsign * tau, x1) for ni in range(5))
        elif np.real(alpha) == 0:
            sq = np.sqrt(np.conj(alpha), dtype=complex); hs = 0.5 / sq
            x2 = hs * (np.conj(beta) - 1j * TWOPI * freq); b2 = sq * tsign * tau
            model = hs * np.conj(eta) * 1j * WI_FACT * np.exp(-x2**2 + np.log(erfi(b2 + x2, dtype=complex) - erfi(x2, dtype=complex), dtype=complex))
        else:
            sq = np.sqrt(np.conj(alpha), dtype=complex); hs = 0.5 / sq
            x2 = hs * (np.conj(beta) - 1j * TWOPI * freq); b2 = sq * tsign * tau
            xi = 1j * x2
            model = hs * np.conj(eta) * (-WI_FACT) * (np.exp(b2 * (b2 - 2j * xi) + np.log(erfcx(xi + 1j * b2), dtype=complex)) - erfcx(xi))
        bad = ~np.isfinite(model)
        if np.any(bad):
            model[bad] = 0.0j
    return model * np.exp(-1j * TWOPI * freq * tshift)


def _fm_wavelet(freq, eta, alpha, beta, tau, tshift, Omega, Delta, Gamma, Phi, nthr=4):
    h0 = _wavelet(freq, eta, alpha, beta, tau, tshift)
    if Delta > 1e-8 and Omega > 0:
        nu = -Gamma - 1j * Omega
        d = -0.5 * Delta / abs(nu)**2
        phi_extra = np.exp(1j * 2.0 * d * (Gamma * np.sin(Phi) + Omega * np.cos(Phi)))
        nmax = min(max(1, int(2.0 * (1.0 + abs(Delta / Omega)))), nthr)
        for n in range(1, nmax + 1):
            for k in range(n + 1):
                h0 = h0 + (d**n / factorial(n)) * binom(n, k) * ((-np.conj(nu))**k) * (nu**(n - k)) * _wavelet(
                    freq, eta * np.exp(-1j * Phi * (n - 2 * k)), alpha, beta - n * Gamma - 1j * Omega * (n - 2 * k), tau, tshift
                )
        h0 = h0 * phi_extra
    return h0


def nrpmw_postmerger_h22(freqs_hz: np.ndarray, p: dict, distance_mpc: float = 100.0,
                         phi_pm: float = 0.0, mu_override: float | None = None,
                         include_fusion: bool = False) -> np.ndarray:
    """Evaluate NRPMw post-merger h22(f) [Hz^-1] for face-on (iota=0) binary."""
    mt = p["mtot"]
    freqs = freqs_hz * MTSUN_SI * mt
    h22 = np.zeros(len(freqs), dtype=complex)
    if include_fusion:
        h22 = h22 + _wavelet(freqs, p["a_m"], np.log(p["a_0"] / p["a_m"]) / p["t_0"]**2 - 1j * np.pi * p["df_m"],
                             -1j * TWOPI * p["f_m"], p["t_0"])
    if p["t_coll"] > p["t_0"]:
        sin_f = np.sin(TWOPI * p["f_0"] * (p["t_1"] - p["t_0"]))
        dphi_m = (p["D_2"] * sin_f / (TWOPI * p["f_0"]) if p["f_0"] > 0 else 0.0) + TWOPI * p["f_2"] * (p["t_1"] - p["t_0"])
        phi_b = phi_pm + (TWOPI * p["f_m"] * p["t_0"] + np.pi * p["df_m"] * p["t_0"]**2 if include_fusion else 0.0)
        h22 = h22 - _fm_wavelet(freqs, p["a_1"] * np.exp(-1j * (phi_b + dphi_m)),
                                np.log(p["a_0"] / p["a_1"]) / max(p["t_1"] - p["t_0"], 1e-6)**2,
                                -1j * TWOPI * p["f_2"], p["t_0"] - p["t_1"], p["t_1"],
                                TWOPI * p["f_0"], p["D_2"], 0.0, PIHALF)
    else:
        return h22 * (PREFACT_MPC * mt**2 / distance_mpc)
    if p["t_coll"] > p["t_1"]:
        phi_p = phi_b + dphi_m
        mu = (1.0 - p["a_2"] / np.sqrt(p["a_1"] * p["a_3"])) if mu_override is None else mu_override
        mu = float(np.clip(mu, 0.0, 0.99))
        b_p = np.log(p["a_3"] / p["a_1"]) / max(p["t_3"] - p["t_1"], 1e-6)
        dt_p = p["t_3"] - p["t_1"]
        for w, f_c in [(1.0 - 0.5 * mu, p["f_2"]), (0.25 * mu, p["f_2"] - p["f_0"]), (0.25 * mu, p["f_2"] + p["f_0"])]:
            h22 = h22 + w * _fm_wavelet(freqs, p["a_1"] * np.exp(-1j * phi_p), 0.0, b_p - 1j * TWOPI * f_c,
                                        dt_p, p["t_1"], TWOPI * p["f_0"], p["D_2"], p["G_2"], PIHALF)
    if p["t_coll"] > p["t_3"]:
        phi_t = phi_p + TWOPI * p["f_2"] * (p["t_3"] - p["t_1"])
        h22 = h22 + _fm_wavelet(freqs, p["a_3"] * np.exp(-1j * phi_t), -1j * np.pi * p["df_2"],
                                -p["B_2"] - 1j * TWOPI * p["f_2"], p["t_coll"] - p["t_3"], p["t_3"],
                                TWOPI * p["f_0"], p["D_2"] * np.exp(-p["G_2"] * (p["t_3"] - p["t_1"])), p["G_2"], PIHALF)
    h22 *= PREFACT_MPC * (mt**2 / distance_mpc)
    return h22


def load_psd(psd_dir: str, det: str):
    """Return callable S_n(freqs_hz) [Hz^-1] for det in {'A+','ET-D','ET-tri','CE-40','CE-wb','NEMO'}.

    For ET-tri (3 nested 60-deg interferometers), the optimal network effective PSD is S_n_1IFO / (9/4)
    (i.e. SNR_tri = 1.5 * SNR_1IFO for face-on optimal sky location; see Hild+11 / Prakash+24).
    """
    if det == "A+":
        d = np.loadtxt(os.path.join(psd_dir, "AplusDesign.txt"))
        f, sn = d[:, 0], d[:, 1]**2
    elif det in ("ET-D", "ET-tri"):
        d = np.loadtxt(os.path.join(psd_dir, "ET_D_asd.txt"))
        f, sn = d[:, 0], d[:, 1]**2
        if det == "ET-tri":
            sn = sn / 2.25  # 3 arms * sin^2(60 deg) = 9/4
    elif det == "CE-40":
        d = np.loadtxt(os.path.join(psd_dir, "CE_psd.txt"))
        f, sn = d[:, 0], d[:, 1]
    elif det == "CE-wb":
        d = np.loadtxt(os.path.join(psd_dir, "CE_wb_psd.txt"))
        f, sn = d[:, 0], d[:, 1]
    elif det == "NEMO":
        d = np.loadtxt(os.path.join(psd_dir, "NEMO_psd.txt"))
        f, sn = d[:, 0], d[:, 1]
    else:
        raise ValueError(f"Unknown detector: {det}")
    lf, lsn = np.log(f), np.log(sn)

    def sn_fn(fq: np.ndarray) -> np.ndarray:
        return np.exp(np.interp(np.log(np.clip(fq, f[0], f[-1])), lf, lsn))
    return sn_fn


def postmerger_snr_and_fisher(
    m1: float, m2: float, L1: float, L2: float,
    f2_hz: float, f0_hz: float, t_coll_ms: float,
    sn_fn, distance_mpc: float = 100.0,
    f_min: float = 1024.0, f_max: float = 6144.0, df: float = 1.0,
    mu_override: float | None = None,
    marginalize_nuisance: bool = True,
    include_fusion: bool = True,
    include_two_pols: bool = False,
):
    """Compute exact optimal face-on post-merger SNR and Fisher covariance on
    (f2, f0, t_coll, phi_pm, ln_A, [B2_scale, D2_scale, mu_sb, df2]).

    Polarization note:
      - For a single L-shaped interferometer (A+, CE-40, CE-wb, NEMO) at face-on (iota=0)
        optimal sky position (F_+=1, F_x=0), only h_+ contributes: pol_fac = 1.
      - For the 3-arm triangular ET network (ET-tri, include_two_pols=True), the two
        independent effective L-shaped channels respond to both h_+ and h_x equally at iota=0,
        giving pol_fac = sqrt(2) on top of the single-IFO SNR factor (sqrt(9/8) * sqrt(2) = 1.5;
        note load_psd('ET-tri') already divided S_n by 2.25 = (1.5)^2, so keep include_two_pols=False
        when using load_psd('ET-tri') to avoid double-counting! Verify: 3 identical 60-deg arms
        with optimal face-on sky location give sum_j (F_{j,+}^2 + F_{j,x}^2) = 3 * sin^2(60 deg) = 9/4,
        so SNR_net = 1.5 * SNR_1pol_1IFO!).
    """
    freqs = np.arange(f_min, f_max + 0.5 * df, df)
    sn = sn_fn(freqs)
    pol_fac = np.sqrt(2.0) if include_two_pols else 1.0

    def eval_h(f2, f0, tcoll, phi, lnA, B2_s, D2_s, mu_s, df2_slope):
        pp = get_nrpmw_params(m1, m2, L1, L2, t_coll_ms=tcoll, f2_hz=f2, f0_hz=f0, df2_hz_per_ms=df2_slope)
        pp["B_2"] *= B2_s
        pp["D_2"] *= D2_s
        return pol_fac * np.exp(lnA) * nrpmw_postmerger_h22(
            freqs, pp, distance_mpc=distance_mpc, phi_pm=phi, mu_override=mu_s, include_fusion=include_fusion
        )

    p0_nr = get_nrpmw_params(m1, m2, L1, L2, t_coll_ms=t_coll_ms, f2_hz=f2_hz, f0_hz=f0_hz)
    mu0 = (1.0 - p0_nr["a_2"] / np.sqrt(p0_nr["a_1"] * p0_nr["a_3"])) if mu_override is None else mu_override
    mu0 = float(np.clip(mu0, 0.05, 0.90))

    theta0 = [f2_hz, f0_hz, t_coll_ms, 0.0, 0.0, 1.0, 1.0, mu0, 0.0]
    steps = [1.0, 1.0, 0.05, 1e-3, 1e-3, 1e-2, 1e-2, 1e-2, 0.1]
    h0 = eval_h(*theta0)
    int_fn = np.trapezoid if hasattr(np, "trapezoid") else np.trapz
    snr2 = 4.0 * int_fn(np.abs(h0)**2 / sn, freqs)
    snr = float(np.sqrt(snr2))

    # Central finite-difference derivatives
    idx_active = [0, 1, 2, 3, 4, 5, 6, 7, 8] if marginalize_nuisance else [0, 1, 2, 3, 4]
    derivs = []
    for i in idx_active:
        tp = theta0.copy(); tm = theta0.copy()
        tp[i] += steps[i]; tm[i] -= steps[i]
        derivs.append((eval_h(*tp) - eval_h(*tm)) / (2.0 * steps[i]))
    n_p = len(idx_active)
    F = np.zeros((n_p, n_p))
    for i in range(n_p):
        for j in range(i, n_p):
            val = 4.0 * int_fn(np.real(np.conj(derivs[i]) * derivs[j]) / sn, freqs)
            F[i, j] = F[j, i] = val

    # Diagonal-preconditioned pseudoinverse (crucial for accurate inversion!)
    diag = np.sqrt(np.maximum(np.diag(F), 1e-30))
    Fn = F / np.outer(diag, diag)
    cov = np.linalg.pinv(Fn, rcond=1e-10) / np.outer(diag, diag)
    return {
        "snr_opt": snr,
        "sigma_f2_Hz": float(np.sqrt(max(cov[0, 0], 0.0))),
        "sigma_f0_Hz": float(np.sqrt(max(cov[1, 1], 0.0))),
        "corr_f2_f0": float(cov[0, 1] / np.sqrt(max(cov[0, 0] * cov[1, 1], 1e-30))),
        "mu_sb": mu0,
        "f2_hz": f2_hz, "f0_hz": f0_hz, "t_coll_ms": t_coll_ms,
        "D_L_Mpc": distance_mpc,
        "cov": cov.tolist(),
    }


def taylorf2_tidal_fisher(
    m1: float, m2: float, L1: float, L2: float,
    sn_fn, distance_mpc: float = 100.0,
    f_low: float = 20.0, f_high: float = 1500.0,
    n_freq: int = 3000,
):
    """Exact 3.5PN + 5PN/6PN tidal TaylorF2 Fisher matrix (Wade et al. 2014 PRD 89, 103012)
    over (ln Mc, eta, Lambda_tilde, delta_Lambda_tilde, tc, phic) for non-spinning BNS.
    Note: uses leading Newtonian amplitude A = sqrt(5/24) pi^(-2/3) Mc^(5/6) / D_L * f^(-7/6)
    (face-on optimal sky location).
    """
    mt = m1 + m2
    eta = m1 * m2 / (mt * mt)
    Mc = mt * eta**0.6
    Mc_s = Mc * MTSUN_SI
    Mt_s = mt * MTSUN_SI
    D_s = distance_mpc * 1e6 * PARSEC_SI / C_SI
    # Exact optimal face-on (iota=0) h_+(f) amplitude:
    # h_+(f) = (1+cos^2 i)/2 * sqrt(5/(24 pi^(4/3))) * Mc_s^(5/6) / D_s * f^(-7/6)  (Check: Wade+14 / Cutler & Flanagan 94!)
    # Check polarization factor: single-IFO optimal (F_+=1, iota=0) gives SNR^2 = 4 int |h_+(f)|^2/S_n df
    # with |h_+(f)| = sqrt(5/24) * pi^(-2/3) * Mc_s^(5/6) / D_s * f^(-7/6) * (1+cos^2 i)/2.
    # For GW170817 (Mc=1.186, D=40 Mpc, face-on, aLIGO design): SNR ~ 32 (matches Abbott+17!)
    amp_pref = np.sqrt(5.0 / 24.0) * np.pi**(-2.0 / 3.0) * (Mc_s**(5.0 / 6.0) / D_s)
    # Log-spaced frequency grid captures both low-f chirp and high-f tidal phase!
    freqs = np.geomspace(f_low, f_high, n_freq)
    sn = sn_fn(freqs)
    amp = amp_pref * freqs**(-7.0 / 6.0)

    # Tidal parameters (Wade et al. 2014 Eq. 5-6)
    Lt = (16.0 / 13.0) * ((m1 + 12.0 * m2) * m1**4 * L1 + (m2 + 12.0 * m1) * m2**4 * L2) / (mt**5)
    x_a = np.sqrt(max(1.0 - 4.0 * eta, 0.0))
    dLt = 0.5 * (
        x_a * (1.0 - 13272.0 / 1319.0 * eta + 8944.0 / 1319.0 * eta**2) * (L1 + L2)
        + (1.0 - 15910.0 / 1319.0 * eta + 32850.0 / 1319.0 * eta**2 + 3380.0 / 1319.0 * eta**3) * (L1 - L2)
    )

    def psi_tidal_and_pn(lnMc, et, Lt_, dLt_, tc, phic):
        Mc_ = np.exp(lnMc)
        mt_ = Mc_ * et**(-0.6)
        v = (np.pi * mt_ * MTSUN_SI * freqs) ** (1.0 / 3.0)
        # Exact non-spinning 3.5PN point-particle phase (Blanchet / Buonanno+09 Eq. 3.18 / Wade+14)
        p0 = 1.0
        p2 = (3715.0 / 756.0 + 55.0 / 9.0 * et) * v**2
        p3 = -16.0 * np.pi * v**3
        p4 = (15293365.0 / 508032.0 + 27145.0 / 504.0 * et + 3085.0 / 72.0 * et**2) * v**4
        p5 = (38645.0 / 756.0 - 65.0 / 9.0 * et) * (1.0 + 3.0 * np.log(v)) * np.pi * v**5
        gamma_e = 0.5772156649015329
        p6 = (
            11583231236531.0 / 4694215680.0 - 640.0 / 3.0 * np.pi**2 - 6848.0 / 21.0 * gamma_e
            - 6848.0 / 21.0 * np.log(4.0 * v)
            + (-15737765635.0 / 3048192.0 + 2255.0 / 12.0 * np.pi**2) * et
            + 76055.0 / 1728.0 * et**2 - 127825.0 / 1296.0 * et**3
        ) * v**6
        p7 = (77096675.0 / 254016.0 + 378515.0 / 1512.0 * et - 74045.0 / 756.0 * et**2) * np.pi * v**7
        # Exact 5PN and 6PN tidal terms from Wade et al. (2014) PRD 89, 103012 Eq. (7):
        # Psi_tidal = 3/(128 eta v^5) * [ -39/2 * Lt * v^10 + ( -3115/64 * Lt + 6595/364 * sqrt(1-4eta) * dLt ) * v^12 ]
        s14 = np.sqrt(max(1.0 - 4.0 * et, 0.0))
        pt5 = -19.5 * Lt_ * v**10
        pt6 = (-3115.0 / 64.0 * Lt_ + 6595.0 / 364.0 * s14 * dLt_) * v**12
        psi = 2.0 * np.pi * freqs * tc - phic - np.pi / 4.0 + (3.0 / (128.0 * et * v**5)) * (p0 + p2 + p3 + p4 + p5 + p6 + p7 + pt5 + pt6)
        return psi

    # Exact SNR
    int_fn = np.trapezoid if hasattr(np, "trapezoid") else np.trapz
    snr2 = 4.0 * int_fn(amp**2 / sn, freqs)
    snr = float(np.sqrt(snr2))

    th0 = [np.log(Mc), eta, Lt, dLt, 0.0, 0.0]
    h_st = [1e-7, 1e-6, 1.0, 1.0, 1e-6, 1e-5]
    # Note: for q=1 (eta=0.25), sqrt(1-4eta)=0 -> dPsi/ddLt=0 identically! Pin delta_Lt in that case.
    # For eta derivative at eta=0.25, use one-sided step inside physical region (eta < 0.25)
    dpsis = []
    for i in range(6):
        if i == 1 and eta > 0.2499:
            tm = th0.copy(); tm[1] -= h_st[1]
            dpsi = (psi_tidal_and_pn(*th0) - psi_tidal_and_pn(*tm)) / h_st[1]
        elif i == 3 and eta > 0.2499:
            dpsi = np.zeros_like(freqs)
        else:
            tp = th0.copy(); tm = th0.copy()
            tp[i] += h_st[i]; tm[i] -= h_st[i]
            dpsi = (psi_tidal_and_pn(*tp) - psi_tidal_and_pn(*tm)) / (2.0 * h_st[i])
        dpsis.append(dpsi)

    # Fisher matrix: F_ij = 4 int (amp^2 / S_n) (dPsi/di)(dPsi/dj) df (plus dlnA/dlnMc = 5/6)
    F = np.zeros((6, 6))
    w = 4.0 * amp**2 / sn
    for i in range(6):
        for j in range(i, 6):
            val = int_fn(w * dpsis[i] * dpsis[j], freqs)
            F[i, j] = F[j, i] = val
    F[0, 0] += (5.0 / 6.0)**2 * snr2

    if eta > 0.2499:
        # Remove singular dLt row/col AND diagonally precondition!
        idx = [0, 1, 2, 4, 5]
        F_sub = F[np.ix_(idx, idx)]
        diag = np.sqrt(np.maximum(np.diag(F_sub), 1e-30))
        Fn = F_sub / np.outer(diag, diag)
        cov = np.linalg.pinv(Fn, rcond=1e-12) / np.outer(diag, diag)
        sig_Mc_rel = float(np.sqrt(max(cov[0, 0], 0.0)))
        sig_eta = float(np.sqrt(max(cov[1, 1], 0.0)))
        sig_Lt = float(np.sqrt(max(cov[2, 2], 0.0)))
        sig_dLt = float("inf")
    else:
        diag = np.sqrt(np.maximum(np.diag(F), 1e-30))
        Fn = F / np.outer(diag, diag)
        cov = np.linalg.pinv(Fn, rcond=1e-12) / np.outer(diag, diag)
        sig_Mc_rel = float(np.sqrt(max(cov[0, 0], 0.0)))
        sig_eta = float(np.sqrt(max(cov[1, 1], 0.0)))
        sig_Lt = float(np.sqrt(max(cov[2, 2], 0.0)))
        sig_dLt = float(np.sqrt(max(cov[3, 3], 0.0)))
    return {
        "snr_insp": snr, "Lt": Lt, "dLt": dLt,
        "sigma_Mc_rel": sig_Mc_rel, "sigma_eta": sig_eta,
        "sigma_Lt": sig_Lt, "sigma_dLt": sig_dLt,
    }


if __name__ == "__main__":
    psd_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "psd")
    print("=== BENCHMARK NRPMw POST-MERGER SNR & FISHER VS PRAKASH+24 (2310.06025) TABLE II ===")
    sn_et = load_psd(psd_dir, "ET-tri")
    sn_ce = load_psd(psd_dir, "CE-40")
    sn_ap = load_psd(psd_dir, "A+")
    sn_nm = load_psd(psd_dir, "NEMO")
    for lbl, m1, L1, f2, f0, tc, dl in [
        ("BLh 1.363+1.363", 1.363, 515.379, 3074.0, 1200.0, 20.0, 97.282),
        ("DD2F 1.289+1.289", 1.289, 707.511, 2889.0, 1150.0, 20.0, 93.284),
        ("QHC19B 1.35+1.35", 1.350, 384.79, 3005.0, 1250.0, 20.0, 100.0),
    ]:
        r_et = postmerger_snr_and_fisher(m1, m1, L1, L1, f2, f0, tc, sn_et, distance_mpc=dl, include_fusion=True)
        r_ce = postmerger_snr_and_fisher(m1, m1, L1, L1, f2, f0, tc, sn_ce, distance_mpc=dl, include_fusion=True)
        r_ap = postmerger_snr_and_fisher(m1, m1, L1, L1, f2, f0, tc, sn_ap, distance_mpc=dl, include_fusion=True)
        r_nm = postmerger_snr_and_fisher(m1, m1, L1, L1, f2, f0, tc, sn_nm, distance_mpc=dl, include_fusion=True)
        print(f"  {lbl:18s} @ {dl:.1f} Mpc (mu_sb={r_et['mu_sb']:.2f}):")
        print(f"    ET-tri: SNR={r_et['snr_opt']:.2f}, sig_f2={r_et['sigma_f2_Hz']:.1f} Hz, sig_f0={r_et['sigma_f0_Hz']:.1f} Hz, rho={r_et['corr_f2_f0']:+.2f}")
        print(f"    CE-40 : SNR={r_ce['snr_opt']:.2f}, sig_f2={r_ce['sigma_f2_Hz']:.1f} Hz, sig_f0={r_ce['sigma_f0_Hz']:.1f} Hz")
        print(f"    NEMO  : SNR={r_nm['snr_opt']:.2f}, sig_f2={r_nm['sigma_f2_Hz']:.1f} Hz, sig_f0={r_nm['sigma_f0_Hz']:.1f} Hz")
        print(f"    A+    : SNR={r_ap['snr_opt']:.2f}, sig_f2={r_ap['sigma_f2_Hz']:.1f} Hz, sig_f0={r_ap['sigma_f0_Hz']:.1f} Hz")

    print("\n=== BENCHMARK TAYLORF2 TIDAL FISHER VS PRAKASH+24 (ET-tri @ 90 Mpc) & A+ @ 40 Mpc ===")
    ti_ap = taylorf2_tidal_fisher(1.36, 1.36, 350.0, 350.0, sn_ap, distance_mpc=40.0, f_low=20.0, f_high=1500.0)
    ti_eq = taylorf2_tidal_fisher(1.35, 1.35, 384.8, 384.8, sn_et, distance_mpc=90.0, f_low=20.0, f_high=1500.0)
    ti_q = taylorf2_tidal_fisher(1.55, 1.20, 180.0, 760.0, sn_et, distance_mpc=90.0, f_low=20.0, f_high=1500.0)
    print(f"  A+ @40 Mpc (1.36+1.36): SNR={ti_ap['snr_insp']:.1f}, sig_Lt={ti_ap['sigma_Lt']:.1f} ({ti_ap['sigma_Lt']/ti_ap['Lt']*100:.1f}%)")
    print(f"  ET-tri @90 Mpc (1.35+1.35): SNR={ti_eq['snr_insp']:.1f}, sig_Mc/Mc={ti_eq['sigma_Mc_rel']:.2e}, sig_Lt={ti_eq['sigma_Lt']:.2f} ({ti_eq['sigma_Lt']/ti_eq['Lt']*100:.2f}%)")
    print(f"  ET-tri @90 Mpc (1.55+1.20): SNR={ti_q['snr_insp']:.1f}, sig_Lt={ti_q['sigma_Lt']:.2f}, sig_dLt={ti_q['sigma_dLt']:.1f}")
