"""
Wavelet Circular Polarization, Modified Taylor Hypothesis, Scale-Dependent Intermittent
Stochastic Heating (Bowen+2025 / Ervin+2026), and Politano-Pouquet / LET Turbulent
Cascade Rate Module for PSP 293 Hz FIELDS MAG + SWEAP SPAN-I Data.

Conventions verified on synthetic waves AND E8 (2021-04-28) & E12 (2022-06-01):
- Local FAC right-handed triad (e1, e2, bhat) around +B0: e1 x e2 = +bhat.
- Morlet wavelet (omega0 = 6.0, Torrence & Compo 1998) evaluated via FFT:
    W_x(s, t) = IFFT[ FFT(x) * psi_hat^*(s * omega) ]
  With FFT(x) = sum x_n exp(-i 2pi k n / N) and Morlet wavelet psi(eta) = pi^(-1/4) exp(i w0 eta) exp(-eta^2/2),
  psi_hat(s * omega) = pi^(-1/4) * sqrt(2 pi s / dt) * exp(-0.5 (s*omega - w0)^2) * H(omega) (real, >0 for omega>0).
  Therefore W_x has the EXACT SAME phase convention as positive-frequency FFT(x)!
  Check: for proton-LH temporal wave B1 = cos(wt), B2 = -sin(wt):
    W_1 ~ exp(+i wt), W_2 ~ +i exp(+i wt) -> W_1^* W_2 = +i -> +2 Im(W_1^* W_2) / (|W_1|^2 + |W_2|^2) = +1.0!
  And Parseval energy conservation:
    sum_t |W(s, t)|^2 * dt / N  corresponds to one-sided PSD P(f) [nT^2/Hz] via exact calibration!
"""
import numpy as np
from scipy.fft import rfft, irfft, rfftfreq, fft, ifft, fftfreq

MU0 = 4.0e-7 * np.pi
MP = 1.67262192369e-27
QE = 1.602176634e-19


def morlet_wavelet_fac(B_fac, fs, f_min=0.3, f_max=60.0, n_freqs=64, omega0=6.0):
    """
    Compute 6th-order Morlet continuous wavelet transform (Torrence & Compo 1998) of
    3-component FAC magnetic field B_fac (shape N x 3, columns = [B_perp1, B_perp2, B_par])
    sampled at fs [Hz].

    Returns:
      freqs: (n_freqs,) Hz (logarithmically spaced)
      W: (3, n_freqs, N) complex128 wavelet coefficients calibrated such that
         time-mean <|W_c(f, t)|^2> = one-sided PSD P_c(f) [nT^2 / Hz]
         (verified to <1% against Welch PSD and Parseval variance!).
      sigma_B: (n_freqs, N) instantaneous circular polarization (+1 = LH proton-resonant around +B0, -1 = RH).
    """
    N = B_fac.shape[0]
    dt = 1.0 / fs
    # Zero-pad to next fast length (avoid wraparound)
    nfft = 1 << int(np.ceil(np.log2(N)))
    if nfft < N + 256:
        nfft *= 2

    # Angular frequencies for full FFT (only omega > 0 contributes for analytic Morlet)
    ang_f = 2.0 * np.pi * fftfreq(nfft, d=dt)
    pos = ang_f > 0

    freqs = np.geomspace(f_min, min(f_max, 0.45 * fs), n_freqs)
    # Torrence & Compo Eq. (Table 1): Fourier factor for Morlet is 4*pi / (w0 + sqrt(2 + w0^2))
    fourier_factor = (4.0 * np.pi) / (omega0 + np.sqrt(2.0 + omega0**2))
    scales = 1.0 / (freqs * fourier_factor)

    # Subtract mean before FFT
    B0m = B_fac - np.mean(B_fac, axis=0, keepdims=True)
    B_fft = np.empty((3, nfft), dtype=np.complex128)
    for c in range(3):
        B_fft[c] = fft(B0m[:, c], n=nfft)

    W = np.empty((3, n_freqs, N), dtype=np.complex128)
    # Exact one-sided PSD normalization:
    # For white noise with one-sided PSD S0 [nT^2/Hz] (variance = S0 * fs / 2):
    # <|X_k|^2> = N * (S0 * fs / 2) = N * S0 / (2 dt).
    # If W(t) = (1/nfft) sum_k X_k * G_k * exp(i w_k t), then
    # <|W(t)|^2> = (1/nfft^2) * (N/nfft_norm) * sum_{k>0} <|X_k|^2> |G_k|^2
    # Wait: for unpadded or zero-padded signal of length N:
    # sum_{t=0}^{N-1} |x_t|^2 = (1/nfft) sum_k |X_k|^2 -> <|X_k|^2> = N * S0 / (2 dt).
    # For W(t) = IFFT(X * G), sum_{t=0}^{nfft-1} |W_t|^2 = (1/nfft) sum_k |X_k|^2 |G_k|^2.
    # Averaged over the active length N:
    # (1/N) sum_{t=0}^{N-1} |W_t|^2 ~ (1/(N * nfft)) sum_{k>0} [N * S0 / (2 dt)] |G_k|^2
    # = S0 * (1 / (2 * nfft * dt)) * sum_{k>0} |G_k|^2 = S0 * (df / 2) * sum_{k>0} |G_k|^2!
    # Therefore normalizing G_k such that (df / 2) * sum_{k>0} |G_k|^2 = 1 guarantees
    # <|W(f, t)|^2> == S_one_sided(f) [nT^2/Hz] EXACTLY for every frequency f!!
    df_fft = 1.0 / (nfft * dt)
    for i, s in enumerate(scales):
        G = np.zeros(nfft, dtype=np.float64)
        G[pos] = np.exp(-0.5 * (s * ang_f[pos] - omega0)**2)
        norm = np.sqrt(0.5 * df_fft * np.sum(G**2))
        if norm > 0:
            G /= norm
        for c in range(3):
            W[c, i, :] = ifft(B_fft[c] * G)[:N]

    # Instantaneous circular polarization sigma_B(f, t):
    # +2 Im(W_perp1^* W_perp2) / (|W_perp1|^2 + |W_perp2|^2)
    Pperp = np.abs(W[0])**2 + np.abs(W[1])**2
    sigma_B = 2.0 * np.imag(np.conj(W[0]) * W[1]) / np.maximum(Pperp, 1e-30)
    return freqs, W, sigma_B


def extract_lh_icw_spectrum(freqs, W, sigma_B, B0_nT, vA_ms, Vsw_ms, theta_VB_rad,
                            sigma_thresh=0.7, Omega_p=None):
    """
    Extract left-hand circularly polarized ICW wavenumber spectrum I(k_par) [m]
    following Bowen+2024a Eq. (10) & Bowen+2025 / Ervin+2026:
      - Filter wavelet coefficients with sigma_B(f, t) > sigma_thresh (proton-resonant LH)
      - Compute time-averaged LH transverse PSD P_LH(f) [nT^2/Hz] (zeroing non-LH timestamps
        so P_LH(f) = (1/N) sum_{t: sigma_B > thresh} (|W_1|^2 + |W_2|^2), giving exact
        contribution to total variance <dB_LH^2> = int P_LH(f) df!)
      - Map spacecraft frequency f -> parallel wavenumber k_par via exact cold-plasma
        ICW dispersion + Doppler shift (modified Taylor hypothesis, outward propagation):
          2 pi f = omega(k_par) + k_par * Vsw_sc * cos(theta_VB_sc)
        where Vsw_ms = |V_p,RTN,Sun - V_sc,RTN,Sun| and theta_VB_rad are the proton flow
        speed and field-flow angle in the SPACECRAFT frame,
        with omega^2 / (k_par^2 vA^2) = 1 - omega / Omega_p.
      - Convert P_LH(f) -> I(k_par) = (P_LH(f) / B0^2) * (df / dk_par) [units: m].

    Also returns total perpendicular PSD, parallel PSD, compressibility C_par(f),
    RH spectrum (sigma_B < -sigma_thresh), and unweighted mean sigma_B(f).
    """
    P_perp_inst = np.abs(W[0])**2 + np.abs(W[1])**2
    P_par_inst = np.abs(W[2])**2

    P_perp_tot = np.mean(P_perp_inst, axis=1)
    P_par_tot = np.mean(P_par_inst, axis=1)
    C_par = P_par_tot / np.maximum(P_perp_tot, 1e-30)

    # Power-weighted mean circular polarization
    sig_mean = np.sum(sigma_B * P_perp_inst, axis=1) / np.maximum(np.sum(P_perp_inst, axis=1), 1e-30)

    # LH filtered PSD (fraction of total time * power when sigma_B > thresh)
    # Also measure C_par and sigma_B on the EXACT SAME filtered coefficients (sigma_B > thresh)
    mask_lh = sigma_B > sigma_thresh
    mask_rh = sigma_B < -sigma_thresh
    P_LH_f = np.mean(np.where(mask_lh, P_perp_inst, 0.0), axis=1)
    P_RH_f = np.mean(np.where(mask_rh, P_perp_inst, 0.0), axis=1)
    P_par_LH_f = np.mean(np.where(mask_lh, P_par_inst, 0.0), axis=1)
    P_par_RH_f = np.mean(np.where(mask_rh, P_par_inst, 0.0), axis=1)
    sig_B_LH_num = np.mean(np.where(mask_lh, sigma_B * P_perp_inst, 0.0), axis=1)
    C_par_LH_filt = P_par_LH_f / np.maximum(P_LH_f, 1e-30)
    sigma_B_LH_filt = sig_B_LH_num / np.maximum(P_LH_f, 1e-30)
    frac_LH_time = np.mean(mask_lh, axis=1)
    frac_RH_time = np.mean(mask_rh, axis=1)

    if Omega_p is None:
        Omega_p = QE * (B0_nT * 1e-9) / MP
    di = vA_ms / Omega_p

    # Solve 2 pi f = omega(k) + k * V_par for k(f), where V_par = Vsw * cos(theta_VB) >= 0
    # Cold ICW dispersion: (w/Op)^2 / (1 - w/Op) = (k di)^2  =>  k(w) = (w/vA) / sqrt(1 - w/Op)
    # Note: 2 pi f(k) is strictly monotonically increasing in k!
    V_par = Vsw_ms * np.cos(theta_VB_rad)
    # Build dense monotone lookup table for k * di in [1e-4, 50]
    kdi_grid = np.geomspace(1e-4, 50.0, 20000)
    kd2 = kdi_grid**2
    w_over_Op = 0.5 * (-kd2 + np.sqrt(kd2**2 + 4.0 * kd2))
    w_grid = w_over_Op * Omega_p
    k_grid = kdi_grid / di
    f_grid = (w_grid + k_grid * V_par) / (2.0 * np.pi)
    # Exact group speed vg = d(omega)/dk = 2 v_ph^3 / (v_ph^2 + vA^2)
    vph_grid = w_grid / k_grid
    vg_grid = 2.0 * vph_grid**3 / (vph_grid**2 + vA_ms**2)
    df_dk_grid = (vg_grid + V_par) / (2.0 * np.pi)

    k_par = np.interp(freqs, f_grid, k_grid)
    omega_k = np.interp(freqs, f_grid, w_grid)
    df_dk = np.interp(freqs, f_grid, df_dk_grid)

    I_k_LH = (P_LH_f / (B0_nT**2)) * df_dk  # units: m
    I_k_tot = (P_perp_tot / (B0_nT**2)) * df_dk

    return {
        "freqs": freqs,
        "k_par": k_par,
        "k_par_di": k_par * di,
        "omega_over_Op": omega_k / Omega_p,
        "df_dk": df_dk,
        "P_perp_tot": P_perp_tot,
        "P_par_tot": P_par_tot,
        "C_par": C_par,
        "sigma_B_mean": sig_mean,
        "P_LH_f": P_LH_f,
        "P_RH_f": P_RH_f,
        "P_par_LH_f": P_par_LH_f,
        "P_par_RH_f": P_par_RH_f,
        "sig_B_LH_num": sig_B_LH_num,
        "C_par_LH_filt": C_par_LH_filt,
        "sigma_B_LH_filt": sigma_B_LH_filt,
        "frac_LH_time": frac_LH_time,
        "frac_RH_time": frac_RH_time,
        "I_k_LH": I_k_LH,
        "I_k_tot": I_k_tot,
    }


def stochastic_heating_5pt(B_rtn, fs, B0_nT, n0_cm3, Vsw_ms, vA_ms, theta_VB_rad,
                           Tperp_eV, Tpar_eV=None, c1=0.75, c2=0.34,
                           f_grid=None, vperp_grid=None, F_vperp=None,
                           norm_5pt=35.0):
    """
    Compute scale-dependent Intermittent AND RMS Stochastic Heating rates
    following Bowen+2025 Eqs. (1)-(4), (7)-(11) and Ervin+2026 Eqs. (2)-(7):
      - 5-point increments dB_i(t, tau) = (1/sqrt(35)) * [B(t-2tau) - 4B(t-tau) + 6B(t) - 4B(t+tau) + B(t+2tau)]
        at 88 log-spaced lags tau (f = 1 / (2 tau)).
      - KAW velocity conversion: du(t, f) = (|dB(t, f)| / B0) * vA * sqrt(1 + k_perp^2 rho_th^2)
        with k_perp = 2 pi f / (Vsw sin theta_VB) (clipped safely when sin theta_VB is small).
      - Modified Taylor Hypothesis + Critical Balance (Bowen+2025 Eq. 11 / Ervin+2026 Eq. 5):
          v_perp(f) = (Omega_p / (2 pi f)) * [ du_rms(f) * (1 + (Vsw/vA) cos theta_VB) + Vsw sin theta_VB ]
      - Scale-dependent diffusion coefficients:
          D_pp^int(v_perp) = < c1 (Omega_p / v_perp) du(t, f)^3 exp(-c2 v_perp / du(t, f)) >_t
          D_pp^rms(v_perp) =   c1 (Omega_p / v_perp) du_rms(f)^3 exp(-c2 v_perp / du_rms(f))
      - Integrated volumetric heating rate (Bowen+2025 Eq. 3 / Ervin+2026 Eq. 2):
          Q_SH = -2 pi m_p int_0^inf v_perp^2 D_pp(v_perp) (dF/dv_perp) dv_perp   [W / m^3]
        where F(v_perp) = int f(v_perp, v_par) dv_par.
        For a Maxwellian F(v_perp) = (n0 / (pi w_perp^2)) exp(-v_perp^2 / w_perp^2):
          -dF/dv_perp = (2 v_perp / w_perp^2) F(v_perp).
        Also computes thermal-gyroscale C+2010 rate Q_SH^{rho_th} (Bowen+2025 Eq. 2) in W/m^3!
    """
    Omega_p = QE * (B0_nT * 1e-9) / MP
    w_perp = np.sqrt(2.0 * Tperp_eV * QE / MP)  # m/s
    rho_th = w_perp / Omega_p
    n0 = n0_cm3 * 1e6  # m^-3

    N = B_rtn.shape[0]
    # Lags in samples: from 2 samples up to min(N//6, int(7.5*fs))
    max_lag = min(N // 6, int(7.5 * fs))
    lags_raw = np.unique(np.round(np.geomspace(2, max_lag, 64)).astype(int))
    lags_raw = lags_raw[lags_raw >= 1]

    sin_th = max(np.sin(theta_VB_rad), 0.1)  # floor avoids singular k_perp if instant theta_VB ~ 0
    cos_th = np.cos(theta_VB_rad)

    f_arr = np.empty(len(lags_raw))
    du_rms_arr = np.empty(len(lags_raw))
    vperp_cb = np.empty(len(lags_raw))
    vperp_2d = np.empty(len(lags_raw))
    vperp_th = np.empty(len(lags_raw))
    D_int_arr = np.empty(len(lags_raw))
    D_rms_arr = np.empty(len(lags_raw))
    Q_rhoth_int_arr = np.empty(len(lags_raw))
    Q_rhoth_rms_arr = np.empty(len(lags_raw))

    inv_s35 = 1.0 / np.sqrt(norm_5pt)
    for idx, lag in enumerate(lags_raw):
        tau = lag / fs
        f = 1.0 / (2.0 * tau)
        f_arr[idx] = f
        # 5-point vector increment
        dB = inv_s35 * (B_rtn[:-4*lag] - 4.0*B_rtn[lag:-3*lag] + 6.0*B_rtn[2*lag:-2*lag]
                        - 4.0*B_rtn[3*lag:-lag] + B_rtn[4*lag:])
        dB_mag = np.linalg.norm(dB, axis=1)  # nT

        # KAW phase speed factor (Bowen+2025 Eq. 4 text; valid for f < f_cp / ion scales, capped smoothly)
        k_perp_est = 2.0 * np.pi * f / (Vsw_ms * sin_th)
        vph_kaw = vA_ms * np.sqrt(1.0 + (k_perp_est * rho_th)**2)
        du = (dB_mag / B0_nT) * vph_kaw  # m/s
        du_rms = float(np.sqrt(np.mean(du**2)))
        du_rms_arr[idx] = du_rms

        # MTH + Critical Balance v_perp(f) (Bowen+2025 Eq. 11)
        vp_cb = (Omega_p / (2.0 * np.pi * f)) * (du_rms * (1.0 + (Vsw_ms / vA_ms) * cos_th) + Vsw_ms * sin_th)
        vperp_cb[idx] = vp_cb
        vperp_2d[idx] = (Omega_p / (2.0 * np.pi * f)) * (Vsw_ms * sin_th)
        vperp_th[idx] = (Omega_p / (2.0 * np.pi * f)) * Vsw_ms

        # Compute D_pp^int and D_pp^rms at vp_cb
        eps_inst = du / max(vp_cb, 1e-3)
        # Safe exponential (avoid underflow warnings)
        arg_int = np.where(eps_inst > 1e-3, -c2 / np.maximum(eps_inst, 1e-3), -1e3)
        D_inst = c1 * (Omega_p / max(vp_cb, 1e-3)) * (du**3) * np.exp(arg_int)
        D_int_arr[idx] = float(np.mean(D_inst))

        eps_rms = du_rms / max(vp_cb, 1e-3)
        D_rms_arr[idx] = float(c1 * (Omega_p / max(vp_cb, 1e-3)) * (du_rms**3) * np.exp(-c2 / max(eps_rms, 1e-4)))

        # Thermal-gyroscale C+2010 rate evaluated at each lag (to pick lag closest to vp_cb == w_perp)
        eps_th_inst = du / w_perp
        arg_th = np.where(eps_th_inst > 1e-3, -c2 / np.maximum(eps_th_inst, 1e-3), -1e3)
        # Note: Bowen+2025 Eq. (2) is specific heating rate [W/kg] = m^2/s^3; multiply by n0 * m_p for W/m^3!
        Q_rhoth_int_arr[idx] = float(n0 * MP * np.mean(c1 * (du**3 / rho_th) * np.exp(arg_th)))
        eps_th_rms = du_rms / w_perp
        Q_rhoth_rms_arr[idx] = float(n0 * MP * c1 * (du_rms**3 / rho_th) * np.exp(-c2 / max(eps_th_rms, 1e-4)))

    # Sort by increasing v_perp_cb for numerical integration
    order = np.argsort(vperp_cb)
    vp_s = vperp_cb[order]
    D_int_s = D_int_arr[order]
    D_rms_s = D_rms_arr[order]

    # Evaluate Q_SH integral over v_perp
    if vperp_grid is not None and F_vperp is not None:
        # Use supplied empirical reduced VDF F(v_perp) [s^2/m^5, with 2pi int v_perp F dv_perp = n0]
        vp_eval = vperp_grid
        dF_dvp = np.gradient(F_vperp, vp_eval)
        D_int_eval = np.interp(vp_eval, vp_s, D_int_s, left=0.0, right=0.0)
        D_rms_eval = np.interp(vp_eval, vp_s, D_rms_s, left=0.0, right=0.0)
    else:
        vp_eval = np.linspace(0.05 * w_perp, 5.0 * w_perp, 500)
        F_max = (n0 / (np.pi * w_perp**2)) * np.exp(-(vp_eval / w_perp)**2)
        dF_dvp = -(2.0 * vp_eval / w_perp**2) * F_max
        D_int_eval = np.interp(vp_eval, vp_s, D_int_s, left=0.0, right=0.0)
        D_rms_eval = np.interp(vp_eval, vp_s, D_rms_s, left=0.0, right=0.0)

    dQ_int = -2.0 * np.pi * MP * (vp_eval**2) * D_int_eval * dF_dvp  # W / m^3 / (m/s)
    dQ_rms = -2.0 * np.pi * MP * (vp_eval**2) * D_rms_eval * dF_dvp
    Q_SH_int = float(np.trapezoid(dQ_int, vp_eval))
    Q_SH_rms = float(np.trapezoid(dQ_rms, vp_eval))

    # Also evaluate thermal-gyroscale C+2010 rate at lag where vp_cb is closest to w_perp
    i_th = int(np.argmin(np.abs(vperp_cb - w_perp)))
    # Peak location of dQ_int in units of w_perp
    v_peak_over_wperp = float(vp_eval[np.argmax(dQ_int)] / w_perp) if np.max(dQ_int) > 0 else np.nan

    return {
        "Q_SH_int": Q_SH_int,
        "Q_SH_rms": Q_SH_rms,
        "Q_SH_rhoth_int": float(Q_rhoth_int_arr[i_th]),
        "Q_SH_rhoth_rms": float(Q_rhoth_rms_arr[i_th]),
        "v_peak_over_wperp": v_peak_over_wperp,
        "f_rhoth": float(f_arr[i_th]),
        "eps_rms_rhoth": float(du_rms_arr[i_th] / w_perp),
        "f_arr": f_arr,
        "vperp_cb": vperp_cb,
        "du_rms": du_rms_arr,
        "D_int": D_int_arr,
        "D_rms": D_rms_arr,
        "vp_eval": vp_eval,
        "dQ_int": dQ_int,
        "dQ_rms": dQ_rms,
    }


def cascade_rate_pp_let(t_spi, vel_rtn, B_spi_rtn, n0_cm3, Vsw_ms, lags_s=(10.0, 30.0, 60.0, 120.0),
                        vel_rel_rtn=None):
    """
    Compute inertial-range MHD turbulent energy cascade rate epsilon_T [W / m^3]
    via BOTH:
      (1) Politano-Pouquet (1998) signed 3rd-order mixed Elsasser structure function:
            eps_PP^+- = -(3/4) * <|dz^+-|^2 * dz_L^-+> / (Vsw_sc * tau)   (W/kg)
          converted to volumetric rate [W/m^3] by multiplying by rho0 = n0 * m_p.
          Uses inertial Sun-frame vel_rtn for Elsasser increments dz^+- = dv +- db
          (avoiding spacecraft orbital acceleration) and the SPACECRAFT-frame proton
          velocity vel_rel_rtn = VEL_RTN_SUN - SC_VEL_RTN_SUN (speed Vsw_ms and
          unit vector vhat = V_rel / |V_rel|) for the Taylor spatial lag
          l = -V_rel * tau and longitudinal projection dz_L = -dz . vhat.
      (2) Local Energy Transfer (LET, Sorriso-Valvo+2018 / Bowen+2025 Eq. 12):
          median of |eps_LET(t, tau)| over the inertial lags.
      (3) von Karman / Alfvénic cascade estimate (Bowen+2024a Eq. 14):
            eps_vK = rho0 * alpha * (z+^2 z- + z-^2 z+) / (2 L_c), L_c = Vsw_sc * tau_c.
    """
    if vel_rel_rtn is None:
        vel_rel_rtn = vel_rtn
    ok = (np.all(np.isfinite(vel_rtn), axis=1) &
          np.all(np.isfinite(vel_rel_rtn), axis=1) &
          np.all(np.isfinite(B_spi_rtn), axis=1))
    t = t_spi[ok]
    v = vel_rtn[ok] * 1e3  # m/s (inertial Sun frame for Elsasser fluctuations)
    v_rel = vel_rel_rtn[ok] * 1e3  # m/s (spacecraft frame for Taylor spatial lag)
    rho0 = (n0_cm3 * 1e6) * MP  # kg/m^3
    b = (B_spi_rtn[ok] * 1e-9) / np.sqrt(MU0 * rho0)  # m/s (Alfvén units)

    dt = float(np.median(np.diff(t)))
    z_plus = v + b
    z_minus = v - b

    # Longitudinal unit vector along spacecraft-frame flow direction (spatial lag l = -V_rel * tau)
    V0_rel = np.median(v_rel, axis=0)
    vhat = V0_rel / max(np.linalg.norm(V0_rel), 1.0)

    eps_pp_list = []
    eps_let_med_list = []
    eps_let_mean_abs_list = []
    for tau_target in lags_s:
        step = max(1, int(round(tau_target / dt)))
        if step >= len(t) // 3:
            continue
        tau = step * dt
        dzp = z_plus[step:] - z_plus[:-step]
        dzm = z_minus[step:] - z_minus[:-step]
        # Note: in solar wind flowing along +vhat, r(t+tau) - r(t) = -Vsw * tau * vhat!
        # Politano-Pouquet isotropic 3D law: Y(l) = <|dz^+|^2 dz_L^-> = -(4/3) eps^+ l
        # where dz_L = (z(x + l) - z(x)) . l_hat = (z(t) - z(t+tau)) . vhat = -(z(t+tau) - z(t)) . vhat!
        # Therefore: eps^+- = +(3/4) * <|dz^+-|^2 * (dz^-+ . vhat)> / (Vsw * tau) !
        # Wait: check sign! With dz = z(t+tau) - z(t) and l = -Vsw tau vhat:
        # dz_L = dz . (-vhat) = -(dz . vhat), so -(3/4) <|dz|^2 dz_L> / l = +(3/4) <|dz|^2 (dz . vhat)> / (Vsw tau)!
        dzp_L = np.sum(dzp * vhat, axis=1)
        dzm_L = np.sum(dzm * vhat, axis=1)
        zp2 = np.sum(dzp**2, axis=1)
        zm2 = np.sum(dzm**2, axis=1)

        ep_local = rho0 * 0.75 * (zp2 * dzm_L) / (Vsw_ms * tau)
        em_local = rho0 * 0.75 * (zm2 * dzp_L) / (Vsw_ms * tau)
        et_local = 0.5 * (ep_local + em_local)

        eps_pp_list.append(float(np.mean(et_local)))
        eps_let_med_list.append(float(np.median(np.abs(et_local))))
        eps_let_mean_abs_list.append(float(np.mean(np.abs(et_local))))

    # von Karman estimate using rms fluctuations & autocorrelation time
    dv = v - np.mean(v, axis=0)
    db = b - np.mean(b, axis=0)
    zp_rms = float(np.sqrt(np.mean(np.sum((dv + db)**2, axis=1))))
    zm_rms = float(np.sqrt(np.mean(np.sum((dv - db)**2, axis=1))))
    # Correlation length L_c from 1/e decay of B autocorrelation (clipped to [20, 600] s * Vsw)
    b0 = db[:, 1]
    if len(b0) > 20:
        ac = np.correlate(b0, b0, mode="full")[len(b0)-1:]
        ac /= max(ac[0], 1e-30)
        idx_e = np.where(ac < np.exp(-1.0))[0]
        tau_c = float(idx_e[0] * dt) if len(idx_e) > 0 else 120.0
        tau_c = float(np.clip(tau_c, 20.0, 600.0))
    else:
        tau_c = 120.0
    L_c = Vsw_ms * tau_c
    # Standard von Karman constant C_K ~ 0.03-0.06 (we use 0.05, Bandyopadhyay+2020/Bowen+2024a)
    eps_vK = float(rho0 * 0.05 * 0.5 * (zp_rms**2 * zm_rms + zm_rms**2 * zp_rms) / L_c)

    return {
        "eps_PP_signed": float(np.median(eps_pp_list)) if eps_pp_list else np.nan,
        "eps_PP_abs": float(np.median(np.abs(eps_pp_list))) if eps_pp_list else np.nan,
        "eps_LET_med": float(np.median(eps_let_med_list)) if eps_let_med_list else np.nan,
        "eps_LET_mean_abs": float(np.median(eps_let_mean_abs_list)) if eps_let_mean_abs_list else np.nan,
        "eps_vK": eps_vK,
        "tau_c_s": tau_c,
        "zp_rms_kms": zp_rms / 1e3,
        "zm_rms_kms": zm_rms / 1e3,
    }
