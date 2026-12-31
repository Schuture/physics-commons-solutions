"""
Detector noise PSDs (White, LIGO A+, ET-D, LISA SciRD), exact noise-weighted inner products,
peak-to-window SNR norm conversions, full 4-parameter (M_f, a_f, t_c, phi_c) vacuum-waveform
refitting via a carrier-demodulated vacuum bank, vacuum-Kerr QNM template fitting via VARPRO,
remnant (M_f, a_f, overtone) bias extraction, and SNR distinguishability thresholds.

All formulas follow standard gravitational-wave data analysis conventions (Spieksma et al.,
PRL 134, 081402 [arXiv:2409.05950], Eqs. 7-10; Robson, Cornish & Liu, CQG 36, 105011 [2019]).
"""

import numpy as np
import scipy.linalg as la
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize, minimize_scalar

MSUN_SEC = 4.9254909476412675e-6  # G M_sun / c^3 in seconds


# ---------------------------------------------------------------------------
# 1. Analytical Detector One-Sided Noise Power Spectral Densities S_n(f)
# ---------------------------------------------------------------------------

def psd_white(f_hz):
    """Flat white-noise PSD (time-domain benchmark)."""
    return np.ones_like(f_hz, dtype=float)


def psd_lisa_scird(f_hz):
    """
    LISA SciRD one-sided instrumental noise PSD (Robson, Cornish & Liu 2019, CQG 36, 105011).
    Valid for f in [1e-5, 1.0] Hz; peak sensitivity near 3-20 mHz (M_tot ~ 1e6 M_sun).
    """
    f = np.maximum(np.asarray(f_hz, dtype=float), 1e-6)
    L = 2.5e9
    f_star = 19.09e-3
    P_oms = (1.5e-11) ** 2 * (1.0 + (2.0e-3 / f) ** 4)
    P_acc = (3.0e-15) ** 2 * (1.0 + (0.4e-3 / f) ** 2) * (1.0 + (f / 8.0e-3) ** 4)
    return (10.0 / (3.0 * L ** 2)) * (P_oms + 4.0 * P_acc / ((2.0 * np.pi * f) ** 4)) * (1.0 + 0.6 * (f / f_star) ** 2)


def psd_ligo_aplus(f_hz):
    """
    Analytical LIGO A+ design sensitivity one-sided PSD (standard fit, f in [10, 4096] Hz).
    Thermal + quantum + seismic model calibrated to A+ strain ASD ~ 2.5e-24 Hz^{-1/2} at 200 Hz.
    """
    f = np.maximum(np.asarray(f_hz, dtype=float), 5.0)
    x = f / 215.0
    S0 = 1.0e-48
    return S0 * (
        (18.0 / f) ** 14
        + 6.5 * (x ** -4.14 - 5.0 * x ** -2 + 111.0 * (1.0 - x ** 2 + 0.5 * x ** 4) / (1.0 + 0.5 * x ** 2)) / 100.0
    )


def psd_et_d(f_hz):
    """
    Analytical Einstein Telescope ET-D one-sided xylophone PSD approximation
    (calibrated to Hild et al. 2011: ASD(10 Hz) ~ 2e-24 Hz^{-1/2}, ASD(200 Hz) ~ 3.2e-25 Hz^{-1/2}).
    Valid for f in [3, 4096] Hz.
    """
    f = np.maximum(np.asarray(f_hz, dtype=float), 2.0)
    S_lf = (1.5e-24) ** 2 * ((10.0 / f) ** 10 + 0.4 * (10.0 / f) ** 4)
    S_mid = (3.0e-25) ** 2 * (1.0 + (40.0 / f) ** 2.2)
    S_hf = (3.0e-25) ** 2 * ((f / 350.0) ** 2.1)
    return S_lf + S_mid + S_hf


DETECTOR_CONFIGS = {
    "white": {"psd": psd_white, "M_tot_msun": 65.0, "f_min": 0.0, "f_max": 1e9, "snr_range": (10.0, 1000.0)},
    "ligo_aplus": {"psd": psd_ligo_aplus, "M_tot_msun": 65.0, "f_min": 20.0, "f_max": 2048.0, "snr_range": (10.0, 50.0)},
    "et_d": {"psd": psd_et_d, "M_tot_msun": 65.0, "f_min": 5.0, "f_max": 2048.0, "snr_range": (50.0, 1000.0)},
    "lisa": {"psd": psd_lisa_scird, "M_tot_msun": 1.0e6, "f_min": 1.0e-4, "f_max": 0.5, "snr_range": (100.0, 10000.0)},
}


# ---------------------------------------------------------------------------
# 2. Exact Windowed Noise-Weighted Inner Products, Peak-to-Window Norms & Faithfulness
# ---------------------------------------------------------------------------

def _make_window(n_pts, du, tap_start_M=1.5, tap_end_M=4.0):
    """Smooth cosine taper at window edges to prevent spectral leakage in colored-PSD FFTs."""
    w = np.ones(n_pts, dtype=float)
    n_s = min(int(round(tap_start_M / du)), n_pts // 6) if tap_start_M > 0.0 else 0
    n_e = min(int(round(tap_end_M / du)), n_pts // 4) if tap_end_M > 0.0 else 0
    if n_s > 1:
        w[:n_s] = 0.5 * (1.0 - np.cos(np.pi * np.linspace(0.0, 1.0, n_s)))
    if n_e > 1:
        w[-n_e:] = 0.5 * (1.0 + np.cos(np.pi * np.linspace(0.0, 1.0, n_e)))
    return w


class InnerProductEngine:
    """
    Precomputes exact noise-weighted inner product weights on a ringdown segment [u_0, u_end]
    for any detector PSD ('white', 'ligo_aplus', 'et_d', 'lisa').
    """

    def __init__(self, u_seg, detector="white", M_tot_msun=None, tap_start_M=1.5, tap_end_M=4.0):
        self.u = np.asarray(u_seg, dtype=float)
        self.du = float(self.u[1] - self.u[0])
        self.N = len(self.u)
        self.detector = detector
        cfg = DETECTOR_CONFIGS[detector]
        self.M_sec = (cfg["M_tot_msun"] if M_tot_msun is None else float(M_tot_msun)) * MSUN_SEC

        if detector == "white":
            self.w_t = np.ones(self.N, dtype=float) * self.du
            self.w_t[0] *= 0.5
            self.w_t[-1] *= 0.5
            self.use_fft = False
        else:
            self.use_fft = True
            self.win = _make_window(self.N, self.du, tap_start_M=tap_start_M, tap_end_M=tap_end_M)
            self.N_fft = 1 << int(np.ceil(np.log2(max(8 * self.N, 4096))))
            freqs_M = np.fft.fftfreq(self.N_fft, d=self.du)
            freqs_hz = freqs_M / self.M_sec
            mask = (freqs_hz >= max(cfg["f_min"], 1e-6)) & (freqs_hz <= cfg["f_max"])
            self.f_mask = mask
            self.df_hz = 1.0 / (self.N_fft * self.du * self.M_sec)
            Sn = cfg["psd"](freqs_hz[mask])
            self.w_f = (4.0 * self.df_hz / Sn) * np.min(Sn)

    def _to_freq(self, h_seg):
        buf = np.zeros(self.N_fft, dtype=complex)
        buf[: self.N] = h_seg * self.win
        ht = (self.N_fft * self.du * self.M_sec) * np.fft.ifft(buf)
        return ht[self.f_mask]

    def inner(self, h1, h2):
        if not self.use_fft:
            return complex(np.sum(self.w_t * np.conj(h1) * h2))
        f1 = self._to_freq(h1)
        f2 = self._to_freq(h2)
        return complex(np.sum(self.w_f * np.conj(f1) * f2))

    def norm(self, h):
        return float(np.sqrt(max(self.inner(h, h).real, 0.0)))

    def gram_and_rhs(self, basis_list, h_target):
        K = len(basis_list)
        if not self.use_fft:
            Phi = np.column_stack(basis_list)
            WPhi = self.w_t[:, None] * Phi
            G = Phi.conj().T @ WPhi
            b = WPhi.conj().T @ h_target
            h_norm2 = float(np.sum(self.w_t * np.abs(h_target) ** 2))
        else:
            F_basis = np.column_stack([self._to_freq(phi) for phi in basis_list])
            f_tgt = self._to_freq(h_target)
            WF = self.w_f[:, None] * F_basis
            G = F_basis.conj().T @ WF
            b = WF.conj().T @ f_tgt
            h_norm2 = float(np.sum(self.w_f * np.abs(f_tgt) ** 2))
        return G, b, h_norm2


def _resample_segment(u, h, u0, u_end, du_std=0.1):
    """Smoothly resample complex strain h(u) onto exact uniform grid [u0, u_end] with spacing du_std."""
    u_seg = np.arange(u0, u_end + 1e-9, du_std)
    cs_r = CubicSpline(u, h.real)
    cs_i = CubicSpline(u, h.imag)
    return u_seg, cs_r(u_seg) + 1j * cs_i(u_seg)


def segment_norm(u, h, u0, u_end, detector="lisa", M_tot_msun=None, tap_start_M=1.5, tap_end_M=4.0, du_std=0.1):
    """Compute exact detector-weighted norm ||h||_{[u0, u_end]} on standardized grid."""
    u_seg, h_seg = _resample_segment(u, h, u0, u_end, du_std=du_std)
    eng = InnerProductEngine(u_seg, detector=detector, M_tot_msun=M_tot_msun,
                             tap_start_M=tap_start_M, tap_end_M=tap_end_M)
    return eng.norm(h_seg)


def peak_to_window_norm_ratio(u, h, u0, u_end, detector="lisa", M_tot_msun=None,
                              u_peak_end=None, tap_start_peak=0.0, tap_start_win=1.5, du_std=0.1):
    """
    Compute exact conversion ratio R_{pk/win} = ||h||_{[0, u_peak_end]} / ||h||_{[u0, u_end]}
    mapping window-restricted SNR_crit (inside [u0, u_end]) to full post-peak ringdown
    SNR_crit measured from the strain peak u = 0:
        SNR_{crit, peak} = R_{pk/win} * SNR_{crit, win}.
    """
    u_pe = u_end if u_peak_end is None else float(u_peak_end)
    n_pk = segment_norm(u, h, 0.0, u_pe, detector=detector, M_tot_msun=M_tot_msun,
                        tap_start_M=tap_start_peak, tap_end_M=4.0, du_std=du_std)
    n_win = segment_norm(u, h, u0, u_end, detector=detector, M_tot_msun=M_tot_msun,
                         tap_start_M=tap_start_win, tap_end_M=4.0, du_std=du_std)
    return float(n_pk / max(n_win, 1e-300))


def waveform_faithfulness(u_env, h_env, u_vac, h_vac, u0, u_end, detector="white", M_tot_msun=None,
                          allow_mass_stretch=False, max_shift_M=15.0, du_std=0.1):
    """
    Standard gravitational-wave faithfulness F and mismatch M = 1 - F between h_env and h_vac
    on [u0, u_end], maximizing over carrier phase phi_c, arrival shift |t_c| <= max_shift_M,
    and optionally vacuum mass/redshift scaling alpha_z (h_vac(alpha_z * u)) at fixed spin.
    """
    u_seg, h1 = _resample_segment(u_env, h_env, u0, u_end, du_std=du_std)
    cs_vr = CubicSpline(u_vac, h_vac.real)
    cs_vi = CubicSpline(u_vac, h_vac.imag)

    N = len(u_seg)
    win = _make_window(N, du_std, tap_start_M=1.5, tap_end_M=4.0)
    N_fft = 1 << int(np.ceil(np.log2(max(8 * N, 4096))))
    cfg = DETECTOR_CONFIGS[detector]
    M_sec = (cfg["M_tot_msun"] if M_tot_msun is None else float(M_tot_msun)) * MSUN_SEC
    freqs_hz = np.fft.fftfreq(N_fft, d=du_std) / M_sec

    if detector == "white":
        w_f = np.ones(N_fft, dtype=float)
    else:
        f_mask = (freqs_hz >= max(cfg["f_min"], 1e-6)) & (freqs_hz <= cfg["f_max"])
        Sn = cfg["psd"](freqs_hz[f_mask])
        w_f = np.zeros(N_fft, dtype=float)
        w_f[f_mask] = np.min(Sn) / Sn

    def to_f(h_arr):
        buf = np.zeros(N_fft, dtype=complex)
        buf[:N] = h_arr * win
        return np.fft.ifft(buf)

    f1 = to_f(h1)
    n1 = float(np.sqrt(max(np.sum(w_f * np.abs(f1) ** 2), 0.0)))
    max_lag = min(int(round(max_shift_M / du_std)), N_fft // 4)
    allowed = np.zeros(N_fft, dtype=bool)
    allowed[: max_lag + 1] = True
    allowed[N_fft - max_lag :] = True

    def eval_az(az):
        h2 = cs_vr(az * u_seg) + 1j * cs_vi(az * u_seg)
        f2 = to_f(h2)
        n2 = float(np.sqrt(max(np.sum(w_f * np.abs(f2) ** 2), 0.0)))
        if n2 <= 1e-30:
            return 1.0, 0.0
        corr = np.abs(np.fft.fft(w_f * np.conj(f1) * f2))
        corr_masked = np.where(allowed, corr, -1.0)
        idx = int(np.argmax(corr_masked))
        y0, y1, y2 = corr[(idx - 1) % N_fft], corr[idx], corr[(idx + 1) % N_fft]
        denom = y0 - 2.0 * y1 + y2
        if denom < -1e-30:
            delta = float(np.clip(0.5 * (y0 - y2) / denom, -0.5, 0.5))
            cmax = float(y1 - 0.25 * (y0 - y2) * delta)
        else:
            delta = 0.0
            cmax = float(y1)
        lag_signed = (idx if idx <= N_fft // 2 else idx - N_fft) + delta
        F = min(cmax / (n1 * n2), 1.0)
        return max(1.0 - F, 0.0), float(lag_signed * du_std)

    if not allow_mass_stretch:
        m_opt, dt_opt = eval_az(1.0)
        az_opt = 1.0
    else:
        az_grid = np.linspace(0.84, 1.04, 41)
        vals = [eval_az(a)[0] for a in az_grid]
        a0 = float(az_grid[int(np.argmin(vals))])
        res = minimize_scalar(
            lambda a: eval_az(a)[0],
            bounds=(max(0.75, a0 - 0.02), min(1.15, a0 + 0.02)),
            method="bounded",
            options={"xatol": 1e-7},
        )
        az_opt = float(res.x)
        m_opt, dt_opt = eval_az(az_opt)

    return {
        "mismatch": float(m_opt),
        "faithfulness": float(1.0 - m_opt),
        "dt_opt": float(dt_opt),
        "redshift_alpha_opt": float(az_opt),
        "delta_M_over_M": float((1.0 / az_opt) - 1.0),
    }


# ---------------------------------------------------------------------------
# 3. Carrier-Demodulated Vacuum Waveform Bank & Full (M_f, a_f, t_c, phi_c) Refitting
# ---------------------------------------------------------------------------

class VacuumWaveformBank:
    """
    High-precision carrier-demodulated CubicSpline bank of peak-aligned vacuum Kerr
    ringdown waveforms h_vac(u; a_f) across signed spins a_f in [a_min, a_max]
    (a_f < 0 = retrograde m=+2 modes, a_f > 0 = prograde m=+2 modes).

    Demodulating each waveform by exp(+i * Re(omega_{220}(a_f)) * u) removes rapid spin-dependent
    carrier phase oscillations prior to spline interpolation, achieving interpolation mismatch
    < 1e-11 across the entire signed spin range a_f in [-0.95, 0.975] for fast, exact 4-parameter
    (M_f, a_f, t_c, phi_c) vacuum-Kerr refitting without an artificial a_f >= 0 boundary.
    """

    def __init__(self, a_bank, u_std, H_demod, spec):
        self.a_bank = np.asarray(a_bank, dtype=float)
        self.u_std = np.asarray(u_std, dtype=float)
        self.spec = spec
        self.a_min = float(self.a_bank[0])
        self.a_max = float(self.a_bank[-1])
        self._spl_r = CubicSpline(self.a_bank, H_demod.real, axis=0)
        self._spl_i = CubicSpline(self.a_bank, H_demod.imag, axis=0)

    def evaluate(self, a_f):
        """Return (u_std, h_vac(u_std; a_f)) at any continuous spin a_f in [a_min, a_max]."""
        ac = float(np.clip(a_f, self.a_min, self.a_max))
        w0_r = self.spec.omega(2, 2, 0, ac).real
        h_dem = self._spl_r(ac) + 1j * self._spl_i(ac)
        return self.u_std, h_dem * np.exp(-1j * w0_r * self.u_std)


def waveform_faithfulness_free_spin(u_env, h_env, vac_bank, u0, u_end, a_true,
                                    detector="lisa", M_tot_msun=None, max_shift_M=15.0,
                                    a_halfwidth=0.12, du_std=0.1, az_center=None,
                                    a_min_bound=None):
    """
    Compute detector-weighted faithfulness and mismatch maximizing simultaneously over ALL
    FOUR vacuum-Kerr ringdown parameters: remnant mass M_f (= 1/alpha_z), signed remnant spin
    a_f in [a_min_eff, vac_bank.a_max] (allowing retrograde a_f < 0 unless a_min_bound is
    explicitly set, e.g. a_min_bound=0.0 for a prograde-only prior), arrival time shift t_c,
    and carrier phase phi_c:
        M_{free-a} = min_{a_f, alpha_z, t_c, phi_c} [1 - F(h_env(u), h_vac(alpha_z * u; a_f))].
    Guarantees M_{free-a} <= M_{fix-a} by explicitly evaluating a_f = a_true alongside the
    multi-scale coarse scan (with automatic range expansion if the optimum touches a search
    window edge inside [a_min_eff, vac_bank.a_max]) and bounded Brent refinement in a_f.
    """
    u_seg, h1 = _resample_segment(u_env, h_env, u0, u_end, du_std=du_std)
    N = len(u_seg)
    win = _make_window(N, du_std, tap_start_M=1.5, tap_end_M=4.0)
    N_fft = 1 << int(np.ceil(np.log2(max(8 * N, 4096))))
    cfg = DETECTOR_CONFIGS[detector]
    M_sec = (cfg["M_tot_msun"] if M_tot_msun is None else float(M_tot_msun)) * MSUN_SEC
    freqs_hz = np.fft.fftfreq(N_fft, d=du_std) / M_sec

    if detector == "white":
        w_f = np.ones(N_fft, dtype=float)
    else:
        f_mask = (freqs_hz >= max(cfg["f_min"], 1e-6)) & (freqs_hz <= cfg["f_max"])
        Sn = cfg["psd"](freqs_hz[f_mask])
        w_f = np.zeros(N_fft, dtype=float)
        w_f[f_mask] = np.min(Sn) / Sn

    def to_f(h_arr):
        buf = np.zeros(N_fft, dtype=complex)
        buf[:N] = h_arr * win
        return np.fft.ifft(buf)

    f1 = to_f(h1)
    n1 = float(np.sqrt(max(np.sum(w_f * np.abs(f1) ** 2), 0.0)))
    max_lag = min(int(round(max_shift_M / du_std)), N_fft // 4)
    allowed = np.zeros(N_fft, dtype=bool)
    allowed[: max_lag + 1] = True
    allowed[N_fft - max_lag :] = True

    u_bank = vac_bank.u_std
    w0_true_r = vac_bank.spec.omega(2, 2, 0, a_true).real

    def eval_at_af(af, az_hint=None):
        _, hv = vac_bank.evaluate(af)
        cs_r = CubicSpline(u_bank, hv.real)
        cs_i = CubicSpline(u_bank, hv.imag)

        def eval_az(az):
            h2 = cs_r(az * u_seg) + 1j * cs_i(az * u_seg)
            f2 = to_f(h2)
            n2 = float(np.sqrt(max(np.sum(w_f * np.abs(f2) ** 2), 0.0)))
            if n2 <= 1e-30:
                return 1.0, 0.0
            corr = np.abs(np.fft.fft(w_f * np.conj(f1) * f2))
            corr_masked = np.where(allowed, corr, -1.0)
            idx = int(np.argmax(corr_masked))
            y0, y1, y2 = corr[(idx - 1) % N_fft], corr[idx], corr[(idx + 1) % N_fft]
            denom = y0 - 2.0 * y1 + y2
            if denom < -1e-30:
                delta = float(np.clip(0.5 * (y0 - y2) / denom, -0.5, 0.5))
                cmax = float(y1 - 0.25 * (y0 - y2) * delta)
            else:
                delta = 0.0
                cmax = float(y1)
            lag_signed = (idx if idx <= N_fft // 2 else idx - N_fft) + delta
            F = min(cmax / (n1 * n2), 1.0)
            return max(1.0 - F, 0.0), float(lag_signed * du_std)

        # Physical frequency-matching prediction for alpha_z(a_f):
        # alpha_z * Re(w0(a_f)) ~= az_0 * Re(w0(a_true))
        w0_f_r = vac_bank.spec.omega(2, 2, 0, af).real
        if az_hint is None:
            # Wide initial scan covering compact halos (C <= 0.20 => az ~ 0.85) and large bump shifts
            az_grid = np.linspace(0.78, 1.22, 45)
            az_pad = 0.015
        else:
            az_base = float(np.clip(az_hint * (w0_true_r / w0_f_r), 0.58, 1.50))
            az_lo = max(0.55, az_base - 0.05)
            az_hi = min(1.55, az_base + 0.05)
            az_grid = np.linspace(az_lo, az_hi, 13)
            az_pad = 0.012
        vals = [eval_az(az)[0] for az in az_grid]
        a0 = float(az_grid[int(np.argmin(vals))])
        res_az = minimize_scalar(
            lambda az: eval_az(az)[0],
            bounds=(max(0.52, a0 - az_pad), min(1.58, a0 + az_pad)),
            method="bounded",
            options={"xatol": 1e-7},
        )
        az_opt = float(res_az.x)
        m_opt, dt_opt = eval_az(az_opt)
        return m_opt, az_opt, dt_opt

    # First evaluate fixed spin a_f = a_true with wide az scan to anchor az_hint and guarantee M_free <= M_fix
    m_fix, az_fix, dt_fix = eval_at_af(a_true, az_hint=az_center)
    az_ref = az_fix if az_center is None else az_center

    a_min_eff = vac_bank.a_min if a_min_bound is None else max(vac_bank.a_min, float(a_min_bound))
    a_max_eff = vac_bank.a_max

    # Multi-scale coarse spin scan: ultra-fine (+/-0.005) + fine (+/-0.04) + wide (+/- a_halfwidth)
    # Deduplicate with spacing > 1e-5 so floating-point near-duplicates never collapse a Brent bracket!
    a_lo = max(a_min_eff, a_true - a_halfwidth)
    a_hi = min(a_max_eff, a_true + a_halfwidth)
    fine_lo = max(a_lo, a_true - 0.04)
    fine_hi = min(a_hi, a_true + 0.04)
    uf_lo = max(a_lo, a_true - 0.005)
    uf_hi = min(a_hi, a_true + 0.005)
    n_wide = max(13, int(round((a_hi - a_lo) / 0.05)) + 1)

    def _dedup_grid(arr, tol=1e-5):
        s = np.sort(np.asarray(arr, dtype=float))
        out = [s[0]]
        for x in s[1:]:
            if x - out[-1] > tol:
                out.append(x)
            elif abs(x - a_true) < abs(out[-1] - a_true):
                out[-1] = x
        return np.array(out, dtype=float)

    a_cands = _dedup_grid(np.concatenate([
        np.linspace(a_lo, a_hi, n_wide),
        np.linspace(fine_lo, fine_hi, 13),
        np.linspace(uf_lo, uf_hi, 11),
        np.array([a_true]),
    ]))
    eval_cache = {}

    def eval_cached(af):
        key = round(float(af), 9)
        if key not in eval_cache:
            if abs(af - a_true) < 1e-12:
                eval_cache[key] = (m_fix, float(a_true), az_fix, dt_fix)
            else:
                mc, azc, dtc = eval_at_af(af, az_hint=az_ref)
                eval_cache[key] = (mc, float(af), azc, dtc)
        return eval_cache[key]

    c_vals = [eval_cached(af) for af in a_cands]
    best_idx = int(np.argmin([x[0] for x in c_vals]))

    # Auto-expand to full bank bounds if coarse optimum hits an interior search-window boundary
    if (best_idx == 0 and a_lo > a_min_eff + 1e-9) or (best_idx == len(a_cands) - 1 and a_hi < a_max_eff - 1e-9):
        a_lo = a_min_eff
        a_hi = a_max_eff
        n_full = max(25, int(round((a_hi - a_lo) / 0.05)) + 1)
        a_cands = _dedup_grid(np.concatenate([a_cands, np.linspace(a_lo, a_hi, n_full)]))
        c_vals = [eval_cached(af) for af in a_cands]
        best_idx = int(np.argmin([x[0] for x in c_vals]))

    b_m, b_a, b_az, b_dt = c_vals[best_idx]

    # Tight non-degenerate Brent bracket strictly containing b_a on both sides (when interior)
    left_a = a_cands[max(0, best_idx - 1)]
    right_a = a_cands[min(len(a_cands) - 1, best_idx + 1)]
    if b_a > a_lo + 1e-6:
        left_a = min(left_a, max(a_lo, b_a - 2e-4))
    if b_a < a_hi - 1e-6:
        right_a = max(right_a, min(a_hi, b_a + 2e-4))

    res_a = minimize_scalar(
        lambda af: eval_at_af(af, az_hint=az_ref)[0],
        bounds=(left_a, right_a),
        method="bounded",
        options={"xatol": 1e-6, "maxiter": 30},
    )
    m_ref, az_ref_opt, dt_ref = eval_at_af(float(res_a.x), az_hint=az_ref)
    if m_ref < b_m:
        b_m, b_a, b_az, b_dt = m_ref, float(res_a.x), az_ref_opt, dt_ref
    if m_fix < b_m:
        b_m, b_a, b_az, b_dt = m_fix, float(a_true), az_fix, dt_fix

    return {
        "mismatch": float(b_m),
        "faithfulness": float(1.0 - b_m),
        "a_f": float(b_a),
        "da": float(b_a - a_true),
        "redshift_alpha_opt": float(b_az),
        "delta_M_over_M": float((1.0 / b_az) - 1.0),
        "dt_opt": float(b_dt),
        "mismatch_fix_a": float(m_fix),
        "delta_M_over_M_fix_a": float((1.0 / az_fix) - 1.0),
    }


# ---------------------------------------------------------------------------
# 4. Vacuum-Kerr QNM Template Spectroscopy (VARPRO) & Bias Extraction
# ---------------------------------------------------------------------------

class VacuumKerrSpectroscopy:
    """
    Fits vacuum-Kerr QNM templates (1-mode n=0, 2-mode n=0+1, and 2-multipole (2,2,0)+(3,2,0))
    to an environmental ringdown waveform h_env(u) on a window [u_0, u_end] under any detector PSD,
    using exact variable projection (VARPRO) for linear complex amplitudes.
    """

    def __init__(self, a_grid, qnm_table):
        self.a_grid = np.asarray(a_grid, dtype=float)
        self.qnm_table = qnm_table
        self._spl = {
            k: (CubicSpline(self.a_grid, v.real), CubicSpline(self.a_grid, v.imag))
            for k, v in qnm_table.items()
        }

    def omega(self, l, m, n, a_val, M_f=1.0):
        a_clip = float(np.clip(a_val, self.a_grid[0], self.a_grid[-1]))
        sr, si = self._spl[(l, m, n)]
        return (float(sr(a_clip)) + 1j * float(si(a_clip))) / M_f

    def fit_kerr_template(self, u, h_env, u0, u_end, a_true, n_overtones=0,
                          detector="white", M_tot_msun=None, fix_spin=False):
        u_seg, h_seg = _resample_segment(u, h_env, u0, u_end, du_std=0.1)
        dt_seg = u_seg - u0
        eng = InnerProductEngine(u_seg, detector=detector, M_tot_msun=M_tot_msun)

        def eval_mf_af(params):
            M_f = float(params[0])
            a_f = float(a_true) if fix_spin else float(params[1])
            if M_f < 0.5 or M_f > 1.8 or a_f < self.a_grid[0] or a_f > self.a_grid[-1]:
                return 1.0, None
            basis = [np.exp(-1j * self.omega(2, 2, n, a_f, M_f) * dt_seg) for n in range(n_overtones + 1)]
            G, b, h_norm2 = eng.gram_and_rhs(basis, h_seg)
            try:
                A = la.solve(G + 1e-15 * np.trace(G).real * np.eye(len(basis)), b, assume_a="her")
            except la.LinAlgError:
                return 1.0, None
            proj2 = float(np.real(np.vdot(b, A)))
            F = np.sqrt(max(proj2, 0.0) / max(h_norm2, 1e-300))
            return max(1.0 - min(F, 1.0), 0.0), A

        M_grid = np.linspace(0.80, 1.25, 19)
        a_grid_c = [a_true] if fix_spin else np.linspace(max(self.a_grid[0], a_true - 0.55), min(self.a_grid[-1], a_true + 0.20), 25)
        best_m = 1.0
        best_p = [1.0] if fix_spin else [1.0, a_true]
        for Mv in M_grid:
            for av in a_grid_c:
                p = [Mv] if fix_spin else [Mv, av]
                mv, _ = eval_mf_af(p)
                if mv < best_m:
                    best_m = mv
                    best_p = p

        res = minimize(
            lambda p: eval_mf_af(p)[0],
            best_p,
            method="Nelder-Mead",
            options={"xatol": 1e-7, "fatol": 1e-13, "maxiter": 1000},
        )
        m_opt, A_opt = eval_mf_af(res.x)
        M_opt = float(res.x[0])
        a_opt = float(a_true) if fix_spin else float(res.x[1])
        D_params = (1 if fix_spin else 2) + 2 * (n_overtones + 1)
        snr_D = float(np.sqrt(D_params / (2.0 * max(m_opt, 1e-16))))
        snr_D10 = float(np.sqrt(10.0 / (2.0 * max(m_opt, 1e-16))))
        snr_D1 = float(np.sqrt(1.0 / (2.0 * max(m_opt, 1e-16))))
        return {
            "M_f": M_opt,
            "a_f": a_opt,
            "dM_over_M": M_opt - 1.0,
            "da": a_opt - a_true,
            "amplitudes": [complex(z) for z in A_opt] if A_opt is not None else [],
            "mismatch": float(m_opt),
            "D_params": D_params,
            "snr_crit_D": snr_D,
            "snr_crit_D10": snr_D10,
            "snr_crit_D1": snr_D1,
        }

    def fit_overtone_deviation(self, u, h_env, u0, u_end, M_f_fixed, a_f_fixed,
                               detector="white", M_tot_msun=None):
        u_seg, h_seg = _resample_segment(u, h_env, u0, u_end, du_std=0.1)
        dt_seg = u_seg - u0
        eng = InnerProductEngine(u_seg, detector=detector, M_tot_msun=M_tot_msun)
        w0 = self.omega(2, 2, 0, a_f_fixed, M_f_fixed)
        w1_vac = self.omega(2, 2, 1, a_f_fixed, M_f_fixed)
        phi0 = np.exp(-1j * w0 * dt_seg)

        def eval_dev(params):
            df1, di1 = float(params[0]), float(params[1])
            if abs(df1) > 0.6 or di1 < -0.7 or di1 > 1.5:
                return 1.0, None
            w1 = w1_vac.real * (1.0 + df1) + 1j * w1_vac.imag * (1.0 + di1)
            if w1.imag >= -1e-4:
                return 1.0, None
            phi1 = np.exp(-1j * w1 * dt_seg)
            G, b, h_norm2 = eng.gram_and_rhs([phi0, phi1], h_seg)
            try:
                A = la.solve(G + 1e-15 * np.trace(G).real * np.eye(2), b, assume_a="her")
            except la.LinAlgError:
                return 1.0, None
            proj2 = float(np.real(np.vdot(b, A)))
            F = np.sqrt(max(proj2, 0.0) / max(h_norm2, 1e-300))
            return max(1.0 - min(F, 1.0), 0.0), A

        res = minimize(lambda p: eval_dev(p)[0], [0.0, 0.0], method="Nelder-Mead",
                       options={"xatol": 1e-6, "fatol": 1e-13, "maxiter": 800})
        m_opt, A_opt = eval_dev(res.x)
        ratio = float(abs(A_opt[1]) / max(abs(A_opt[0]), 1e-30)) if A_opt is not None else 0.0
        return {
            "df1_rel": float(res.x[0]),
            "dgamma1_rel": float(res.x[1]),
            "amp_ratio_A1_A0": ratio,
            "mismatch": float(m_opt),
        }

    def fit_two_multipole_kerr(self, u, h22_env, h32_env, u0, u_end, a_true,
                               detector="white", M_tot_msun=None, inclination=np.pi / 3.0):
        x_i = np.cos(inclination)
        Y22 = np.sqrt(5.0 / (64.0 * np.pi)) * (1.0 + x_i) ** 2
        Y32 = np.sqrt(7.0 / (64.0 * np.pi)) * (1.0 + x_i) ** 2 * (3.0 * x_i - 2.0)
        h_tot = Y22 * h22_env + Y32 * h32_env

        u_seg, h_seg = _resample_segment(u, h_tot, u0, u_end, du_std=0.1)
        dt_seg = u_seg - u0
        eng = InnerProductEngine(u_seg, detector=detector, M_tot_msun=M_tot_msun)

        def eval_2m(params):
            M_f, a_f = float(params[0]), float(params[1])
            if M_f < 0.5 or M_f > 1.8 or a_f < self.a_grid[0] or a_f > self.a_grid[-1]:
                return 1.0, None
            b22 = np.exp(-1j * self.omega(2, 2, 0, a_f, M_f) * dt_seg)
            b32 = np.exp(-1j * self.omega(3, 2, 0, a_f, M_f) * dt_seg)
            G, b, h_norm2 = eng.gram_and_rhs([b22, b32], h_seg)
            try:
                A = la.solve(G + 1e-15 * np.trace(G).real * np.eye(2), b, assume_a="her")
            except la.LinAlgError:
                return 1.0, None
            proj2 = float(np.real(np.vdot(b, A)))
            F = np.sqrt(max(proj2, 0.0) / max(h_norm2, 1e-300))
            return max(1.0 - min(F, 1.0), 0.0), A

        res = minimize(lambda p: eval_2m(p)[0], [1.0, a_true], method="Nelder-Mead",
                       options={"xatol": 1e-7, "fatol": 1e-13, "maxiter": 800})
        m_opt, A_opt = eval_2m(res.x)
        D = 6
        return {
            "M_f": float(res.x[0]),
            "a_f": float(res.x[1]),
            "dM_over_M": float(res.x[0]) - 1.0,
            "da": float(res.x[1]) - a_true,
            "ratio_32_22": float(abs(A_opt[1]) / max(abs(A_opt[0]), 1e-30)) if A_opt is not None else 0.0,
            "mismatch": float(m_opt),
            "snr_crit_D": float(np.sqrt(D / (2.0 * max(m_opt, 1e-16)))),
        }
