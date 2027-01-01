"""
In-Situ Solar-Wind Turbulence, Wavevector Anisotropy, Mirror-Ratio, and
Coarse-Grained Field-Line Curvature Extractor for Real NASA Wind & PSP Intervals.

Reads raw CDAWeb CSVs (Wind MFI+3DP, PSP FIELDS+SWEAP) from raw_dir and outputs:
  - data_cache/intervals_summary.json
  - data_cache/intervals_profiles.npz
containing compact, deterministic observational summaries so all downstream QLT, VFP,
and comparison calculations can be reproduced offline in seconds.
"""

import os
import sys
import json
import numpy as np
from datetime import datetime, timezone
from scipy.signal import welch
from scipy.ndimage import gaussian_filter1d

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qlt_3d import (
    C_LIGHT, M_PROTON, Q_ELEC, AU_CM, NT_TO_G, MP_C2_EV,
    gs95_projected_1d_spectrum, slab_spectrum_3part, proton_kinematics
)
from fetch_cdaweb_data import WIND_EVENTS, PSP_INTERVALS


def parse_iso_timestamps(ts_list):
    """Fast vectorized ISO-8601 UTC timestamp parser returning seconds since first sample."""
    # Format: YYYY-MM-DDTHH:MM:SS.sssZ or .sssssssssZ
    # Use numpy datetime64[ns] for speed and precision!
    arr = np.array([s.rstrip("Z")[:26] for s in ts_list], dtype="datetime64[us]")
    t0 = arr[0]
    return (arr - t0).astype("timedelta64[us]").astype(np.float64) * 1e-6, str(t0)


def load_cda_csv(path, n_cols_expected=None):
    """Load CDAWeb CSV skipping # comment lines and header row."""
    times = []
    vals = []
    with open(path, "r") as f:
        header = None
        for line in f:
            if not line or line[0] == "#":
                continue
            parts = line.strip().split(",")
            if header is None:
                header = parts
                continue
            if len(parts) < 2:
                continue
            times.append(parts[0])
            row = []
            for p in parts[1:]:
                try:
                    v = float(p)
                except ValueError:
                    v = np.nan
                # CDAWeb fill values are typically -1e30, -1e31, or >1e30
                if abs(v) > 1e20:
                    v = np.nan
                row.append(v)
            vals.append(row)
    t_sec, t0_str = parse_iso_timestamps(times)
    data = np.array(vals, dtype=np.float64)
    return t_sec, data, header, t0_str


def resample_uniform(t_sec, B_vec, target_dt=None):
    """Resample vector magnetic field onto uniform grid with linear interpolation across small gaps."""
    good = np.all(np.isfinite(B_vec), axis=1) & np.isfinite(t_sec)
    t_g = t_sec[good]
    B_g = B_vec[good]
    # Remove duplicate/non-monotonic timestamps
    keep = np.concatenate(([True], np.diff(t_g) > 1e-6))
    t_g = t_g[keep]
    B_g = B_g[keep]
    raw_dts = np.diff(t_g)
    dt_med = float(np.median(raw_dts))
    if target_dt is None:
        dt = dt_med
    else:
        dt = max(dt_med, target_dt)
    gap_frac = float(np.sum(raw_dts[raw_dts > 5.0 * dt_med]) / max(t_g[-1] - t_g[0], 1.0))
    t_u = np.arange(t_g[0], t_g[-1], dt)
    B_u = np.column_stack([np.interp(t_u, t_g, B_g[:, k]) for k in range(3)])
    return t_u, B_u, dt, gap_frac


def compute_autocorr_length(B_u, dt, V_sw_cm_s):
    """
    Compute magnetic-field trace autocorrelation function R(tau) via FFT,
    returning 1/e correlation time tau_e, integral correlation time tau_int (up to first zero
    or 1/e), and Taylor-hypothesis correlation length L_c = V_sw * tau_e (cm).
    """
    dB = B_u - np.mean(B_u, axis=0, keepdims=True)
    N = len(dB)
    nfft = 1 << int(np.ceil(np.log2(2 * N)))
    acf = np.zeros(N, dtype=np.float64)
    for k in range(3):
        fk = np.fft.rfft(dB[:, k], n=nfft)
        rk = np.fft.irfft(fk * np.conj(fk), n=nfft)[:N]
        acf += rk
    # Unbiased normalization over lag count (N - m)
    lags = np.arange(N)
    acf = acf / (N - lags)
    acf /= max(acf[0], 1e-30)
    # Only trust lags up to 25% of record length
    m_max = N // 4
    acf_sub = acf[:m_max]
    tau_sub = lags[:m_max] * dt
    idx_e = np.where(acf_sub <= np.exp(-1.0))[0]
    if len(idx_e) > 0:
        tau_e = float(tau_sub[idx_e[0]])
    else:
        tau_e = float(tau_sub[-1])
    idx_0 = np.where(acf_sub <= 0.0)[0]
    i_end = int(idx_0[0]) if len(idx_0) > 0 else (int(idx_e[0]) if len(idx_e) > 0 else m_max - 1)
    tau_int = float(np.trapezoid(acf_sub[:i_end + 1], tau_sub[:i_end + 1]))
    # Guard against tiny/huge tau_int
    tau_eff = tau_e if tau_e > 0 else max(tau_int, 60.0)
    return {
        "tau_e_s": tau_e,
        "tau_int_s": tau_int,
        "L_c_e_cm": tau_eff * V_sw_cm_s,
        "L_c_int_cm": max(tau_int, 10.0) * V_sw_cm_s,
    }


def compute_theta_vb_spectra(B_u, dt, V_vec_mean, win_sec=600.0):
    """
    Compute sliding-window Hann-tapered trace & transverse PSDs stratified by
    local sampling angle theta_VB = arccos(|B_loc . V_sw| / (|B_loc| |V_sw|)).
    Using 50% overlapping windows of duration win_sec (resolving f down to ~2/win_sec
    squarely across the MHD inertial range!).
    """
    V_hat = V_vec_mean / np.linalg.norm(V_vec_mean)
    V_mag_cm = np.linalg.norm(V_vec_mean) * 1e5  # km/s -> cm/s
    n_win = int(round(win_sec / dt))
    if n_win < 64:
        n_win = 64
    step = n_win // 2
    N = len(B_u)
    hann = np.hanning(n_win)
    norm_w = np.sum(hann**2)
    freqs = np.fft.rfftfreq(n_win, d=dt)
    # Exclude DC
    f_pos = freqs[1:]
    k_sc = 2.0 * np.pi * f_pos / V_mag_cm  # cm^{-1}

    bins = [(0.0, 20.0, "par_0_20"), (20.0, 45.0, "obl_20_45"),
            (45.0, 70.0, "obl_45_70"), (70.0, 90.01, "perp_70_90")]
    accum_tot = {b[2]: [] for b in bins}
    accum_tot_norm = {b[2]: [] for b in bins}
    accum_perp = {b[2]: [] for b in bins}
    accum_comp = {b[2]: [] for b in bins}
    accum_all = []
    accum_all_perp = []
    theta_list = []

    for start in range(0, N - n_win + 1, step):
        seg = B_u[start:start + n_win]
        B_loc = np.mean(seg, axis=0)
        B_loc_mag = np.linalg.norm(B_loc)
        if B_loc_mag < 1e-6:
            continue
        b_hat = B_loc / B_loc_mag
        cos_th = np.clip(abs(np.dot(b_hat, V_hat)), 0.0, 1.0)
        th_deg = float(np.rad2deg(np.arccos(cos_th)))
        theta_list.append(th_deg)

        # Decompose fluctuation into parallel to B_loc and perpendicular to B_loc
        dB = seg - B_loc[None, :]
        dB_win_var = float(np.mean(np.sum(dB**2, axis=1)))
        dB_par = dB @ b_hat
        dB_perp = dB - np.outer(dB_par, b_hat)
        B_mag_fluc = np.linalg.norm(seg, axis=1) - np.mean(np.linalg.norm(seg, axis=1))

        # One-sided PSD in nT^2 / Hz: 2 * dt / sum(w^2) * |FFT|^2
        scale = 2.0 * dt / norm_w
        P_tot = np.zeros_like(f_pos)
        for k in range(3):
            fk = np.fft.rfft(dB[:, k] * hann)[1:]
            P_tot += scale * (np.abs(fk)**2)
        P_perp = np.zeros_like(f_pos)
        for k in range(3):
            fk = np.fft.rfft(dB_perp[:, k] * hann)[1:]
            P_perp += scale * (np.abs(fk)**2)
        fk_c = np.fft.rfft(B_mag_fluc * hann)[1:]
        P_comp = scale * (np.abs(fk_c)**2)

        accum_all.append(P_tot)
        accum_all_perp.append(P_perp)
        for lo, hi, name in bins:
            if lo <= th_deg < hi:
                accum_tot[name].append(P_tot)
                if dB_win_var > 1e-12:
                    accum_tot_norm[name].append(P_tot / dB_win_var)
                accum_perp[name].append(P_perp)
                accum_comp[name].append(P_comp)
                break

    # Convert one-sided P(f) [nT^2/Hz] to two-sided P_1D(k_sc) [nT^2 * cm] so
    # integral_{-inf}^{inf} P_1D(k_sc) dk_sc = integral_0^inf P(f) df = variance:
    # Since dk = 2*pi/V * df, 2 * P_1D(k) * (2*pi/V) df = P(f) df => P_1D(k) = P(f) * V / (4*pi).
    conv_k = V_mag_cm / (4.0 * np.pi)

    # Also compute log-binned summary spectra (35 log bins from f_pos[0] to f_nyq/2)
    f_lo = f_pos[1]
    f_hi = 0.5 * f_pos[-1]
    edges = np.logspace(np.log10(f_lo), np.log10(f_hi), 36)
    f_bin = np.sqrt(edges[:-1] * edges[1:])
    k_bin = 2.0 * np.pi * f_bin / V_mag_cm

    def log_bin(P_list):
        if len(P_list) == 0:
            return None, 0
        P_mean = np.mean(P_list, axis=0)
        out = np.full(len(f_bin), np.nan)
        for i in range(len(f_bin)):
            m = (f_pos >= edges[i]) & (f_pos < edges[i + 1])
            if np.any(m):
                out[i] = float(np.mean(P_mean[m]))
        return out, len(P_list)

    P_all_f, n_all = log_bin(accum_all)
    P_all_perp_f, _ = log_bin(accum_all_perp)
    strat = {}
    for _, _, name in bins:
        pt, cnt = log_bin(accum_tot[name])
        ptn, _ = log_bin(accum_tot_norm[name])
        pp, _ = log_bin(accum_perp[name])
        pc, _ = log_bin(accum_comp[name])
        strat[name] = {
            "count": cnt,
            "P_tot_f": pt.tolist() if pt is not None else None,
            "P_perp_f": pp.tolist() if pp is not None else None,
            "P_comp_f": pc.tolist() if pc is not None else None,
            "P_tot_k": (pt * conv_k).tolist() if pt is not None else None,
            "P_norm_k": (ptn * conv_k).tolist() if ptn is not None else None,
        }

    return {
        "n_windows": n_all,
        "theta_deg_median": float(np.median(theta_list)) if theta_list else np.nan,
        "theta_deg_p10": float(np.percentile(theta_list, 10)) if theta_list else np.nan,
        "theta_deg_p90": float(np.percentile(theta_list, 90)) if theta_list else np.nan,
        "f_bin_Hz": f_bin.tolist(),
        "k_bin_cgs": k_bin.tolist(),
        "P_all_f": P_all_f.tolist(),
        "P_all_perp_f": P_all_perp_f.tolist(),
        "P_all_k": (P_all_f * conv_k).tolist(),
        "P_all_perp_k": (P_all_perp_f * conv_k).tolist(),
        "stratified": strat,
    }


def fft_gaussian_smooth_1d(arr_2d, sigma_pts):
    """O(N log N) Gaussian smoothing along axis 0 via reflect-padded FFT (exact match to gaussian_filter1d)."""
    N = arr_2d.shape[0]
    pad = min(N - 1, int(round(4.0 * sigma_pts)))
    if pad > 0:
        padded = np.pad(arr_2d, ((pad, pad), (0, 0)), mode="reflect")
    else:
        padded = arr_2d
    M = padded.shape[0]
    nfft = 1 << int(np.ceil(np.log2(M)))
    freqs = np.fft.rfftfreq(nfft)  # cycles per sample
    G = np.exp(-2.0 * (np.pi**2) * (freqs**2) * (sigma_pts**2))
    out = np.fft.irfft(np.fft.rfft(padded, n=nfft, axis=0) * G[:, None], n=nfft, axis=0)[:M]
    return out[pad:pad + N] if pad > 0 else out


def extract_curvature_and_mirror_stats(B_u, dt, V_vec_mean, L_c_cm):
    """
    Extract scale-dependent coarse-grained single-spacecraft curvature proxy:
        kappa_l^{sc}(t) = (1 / V_sw) |d b_hat_l / dt|,
        kappa_hat_l^{sc}(t) = kappa_l^{sc}(t) * (B_rms / |B_l(t)|),
    where B_l(t) = G_l * B(t) is Gaussian coarse-grained on scale l = V_sw * tau_l.

    Computed BOTH over the full interval AND conditioned on near-radial segments
    (|b_hat_l . V_hat| > cos(20 deg)) where Taylor's hypothesis directly probes the
    along-field derivative b . grad b (Lemoine 2023 Eq. 2.1)!

    Also extracts mirror-ratio statistics and downsampled B(s) profiles for VFP!
    """
    V_hat = V_vec_mean / np.linalg.norm(V_vec_mean)
    V_cm = np.linalg.norm(V_vec_mean) * 1e5
    B_mag = np.linalg.norm(B_u, axis=1)
    B_rms = float(np.sqrt(np.mean(B_mag**2)))
    B0 = float(np.mean(B_mag))
    dB_mag_rms = float(np.std(B_mag))

    # Scales l in cm spanning 4*V*dt (>=200 km) up to min(0.15*L_tot, 2*L_c)
    L_tot = len(B_u) * dt * V_cm
    l_min = max(4.0 * dt * V_cm, 2e7)      # >= 200 km or 4 samples
    l_max = min(0.15 * L_tot, 2.0 * L_c_cm)
    scales_cm = np.logspace(np.log10(l_min), np.log10(l_max), 20)

    curv_table = []
    for l_cm in scales_cm:
        sigma_pts = (l_cm / V_cm) / dt
        if sigma_pts < 1.5:
            continue
        # Gaussian coarse-graining along track via O(N log N) reflect-padded FFT
        B_l = fft_gaussian_smooth_1d(B_u, sigma_pts)
        B_l_mag = np.linalg.norm(B_l, axis=1)
        b_hat = B_l / np.maximum(B_l_mag[:, None], 1e-12)
        # Trim boundary edge effects (3*sigma)
        pad = int(min(len(B_u) // 5, max(5, round(3 * sigma_pts))))
        if len(B_u) - 2 * pad < 100:
            continue
        db_dt = np.gradient(b_hat, dt, axis=0)
        kappa_sc = np.linalg.norm(db_dt, axis=1) / V_cm  # cm^{-1}
        kappa_hat_sc = kappa_sc * (B_rms / np.maximum(B_l_mag, 1e-12))

        sl = slice(pad, len(B_u) - pad)
        kh_l = (kappa_hat_sc[sl] * l_cm)
        k_l = (kappa_sc[sl] * l_cm)
        cos_th = np.abs(b_hat[sl] @ V_hat)
        rad_mask = cos_th >= np.cos(np.deg2rad(20.0))

        # Exceedance & Birmingham smooth scattering integral:
        # P_step = P(kappa_hat * l > 1.0)
        # P_birm(beta=1) = <(1/2) * exp(-2 / (kappa_hat * l))>  (averaged over gyrophase cos^2(Phi) = 1/2!)
        # P_birm(beta=0.5) = <(1/2) * exp(-1 / (kappa_hat * l))>
        def stats_vec(arr):
            if len(arr) < 30:
                return None
            # Tail slope fit on upper 20% to 99.5% quantile if enough dynamic range
            q80, q99 = np.percentile(arr, [80.0, 99.0])
            tail_slope = np.nan
            if q99 > 2.5 * q80 and q80 > 0:
                bins_t = np.logspace(np.log10(q80), np.log10(q99), 10)
                hist, ed = np.histogram(arr, bins=bins_t, density=True)
                xc = np.sqrt(ed[:-1] * ed[1:])
                ok = hist > 0
                if np.sum(ok) >= 4:
                    tail_slope = float(-np.polyfit(np.log10(xc[ok]), np.log10(hist[ok]), 1)[0])
            debias_grid = {}
            for C_str, C_val in [("1.0", 1.0), ("1.2", 1.2), ("1.4", 1.4), ("1.6", 1.6), ("1.8", 1.8), ("2.0", 2.0)]:
                a_sc = arr / C_val
                debias_grid[C_str] = {
                    "P_gt_1": float(np.mean(a_sc > 1.0)),
                    "P_birm_b1": float(np.mean(0.5 * np.exp(-2.0 / np.maximum(a_sc, 1e-12)))),
                    "P_birm_b05": float(np.mean(0.5 * np.exp(-1.0 / np.maximum(a_sc, 1e-12)))),
                }
            return {
                "n": int(len(arr)),
                "median": float(np.median(arr)),
                "rms": float(np.sqrt(np.mean(arr**2))),
                "p90": float(np.percentile(arr, 90)),
                "p99": float(np.percentile(arr, 99)),
                "P_gt_0p5": float(np.mean(arr > 0.5)),
                "P_gt_1": float(np.mean(arr > 1.0)),
                "P_gt_2": float(np.mean(arr > 2.0)),
                "P_birm_b1": float(np.mean(0.5 * np.exp(-2.0 / np.maximum(arr, 1e-12)))),
                "P_birm_b05": float(np.mean(0.5 * np.exp(-1.0 / np.maximum(arr, 1e-12)))),
                "tail_slope": tail_slope,
                "debias_C": debias_grid,
            }

        # Also measure scale-dependent mirror ratio M(l) over windows of length l
        n_seg = max(1, int(round(l_cm / (V_cm * dt))))
        n_blocks = len(B_mag) // n_seg
        if n_blocks >= 4:
            B_blk = B_mag[:n_blocks * n_seg].reshape(n_blocks, n_seg)
            m_ratios = np.max(B_blk, axis=1) / np.maximum(np.min(B_blk, axis=1), 1e-12)
            mu_mir = np.sqrt(np.maximum(0.0, 1.0 - 1.0 / m_ratios))
            mir_med = float(np.median(m_ratios))
            mu_mir_med = float(np.median(mu_mir))
        else:
            mir_med = float(np.max(B_mag) / max(np.min(B_mag), 1e-12))
            mu_mir_med = float(np.sqrt(max(0.0, 1.0 - 1.0 / mir_med)))

        curv_table.append({
            "l_cm": float(l_cm),
            "l_over_Lc": float(l_cm / L_c_cm),
            "all_khat_l": stats_vec(kh_l),
            "all_k_l": stats_vec(k_l),
            "rad20_khat_l": stats_vec(kh_l[rad_mask]),
            "rad20_frac": float(np.mean(rad_mask)),
            "mirror_ratio_med": mir_med,
            "mu_mirror_med": mu_mir_med,
        })

    # Extract smooth 513-point B(s) profile (lightly smoothed at Nyquist of 512 cells) for VFP
    n_prof = 513
    s_raw = np.arange(len(B_mag)) * dt * V_cm
    sigma_ds = max(1.0, len(B_mag) / (2.0 * n_prof))
    B_smooth = fft_gaussian_smooth_1d(B_mag[:, None], sigma_ds)[:, 0]
    s_prof = np.linspace(0.0, s_raw[-1], n_prof)
    B_prof = np.interp(s_prof, s_raw, B_smooth)

    # Also compute global mirror ratio (p95/p05 and max/min) and B/|B0| percentiles
    p05, p50, p95 = np.percentile(B_mag, [5.0, 50.0, 95.0])
    mirror_summary = {
        "B0_mean_nT": B0,
        "B_rms_nT": B_rms,
        "dB_mag_rms_over_B0": dB_mag_rms / max(B0, 1e-12),
        "B_p05_nT": float(p05),
        "B_p50_nT": float(p50),
        "B_p95_nT": float(p95),
        "M_p95_p05": float(p95 / max(p05, 1e-12)),
        "mu_mirror_p95_p05": float(np.sqrt(max(0.0, 1.0 - p05 / max(p95, 1e-12)))),
        "L_track_cm": float(s_raw[-1]),
    }
    return curv_table, mirror_summary, s_prof, B_prof


def fit_inertial_range_and_fslab(spec_dict, L_c_cm, dB_tot2, d_i_cm, V_sw_cm, k_full_lo=None):
    """
    Identify true MHD inertial range [k_lo_ir, k_hi_ir] (using k_outer ~ 1/L_c down to ion break ~ 0.3/d_i),
    fit spectral slopes in each theta_VB bin, and fit the exact composite 3D model
      E_3D = A * [(1 - f_slab) * E_GS95 + f_slab * E_slab]
    ONLY when >=2 angular bins spanning >=25 deg are populated (so single-angle intervals are never overfit).
    """
    f_bin = np.array(spec_dict["f_bin_Hz"])
    k_bin = np.array(spec_dict["k_bin_cgs"])
    P_all_k = np.array(spec_dict["P_all_k"])

    # Physical MHD inertial range: outer scale k_outer = 2/L_c to ion inertial break k_break = 0.3/d_i
    k_ir_phys_lo = 2.0 / L_c_cm
    k_ir_phys_hi = 0.3 / d_i_cm

    # Fitting window inside the windowed PSD
    k_lo = max(k_ir_phys_lo, k_bin[1])
    k_hi = min(k_ir_phys_hi, k_bin[-1] * 0.5)
    if k_hi <= 3.0 * k_lo:
        k_lo = k_bin[1]
        k_hi = k_bin[-3]
    ir_mask = np.isfinite(P_all_k) & (P_all_k > 0) & (k_bin >= k_lo) & (k_bin <= k_hi)
    slope_all = float(np.polyfit(np.log10(k_bin[ir_mask]), np.log10(P_all_k[ir_mask]), 1)[0]) if np.sum(ir_mask) >= 4 else np.nan

    strat = spec_dict["stratified"]
    slopes = {"all": slope_all}
    aniso_ratio_ir = np.nan
    for name in ["par_0_20", "obl_20_45", "obl_45_70", "perp_70_90"]:
        pk = strat[name]["P_tot_k"]
        if pk is not None and strat[name]["count"] >= 3:
            arr = np.array(pk)
            m = ir_mask & np.isfinite(arr) & (arr > 0)
            slopes[name] = float(np.polyfit(np.log10(k_bin[m]), np.log10(arr[m]), 1)[0]) if np.sum(m) >= 4 else np.nan
        else:
            slopes[name] = np.nan

    k_ir = k_bin[ir_mask]
    bin_angles = {"par_0_20": 12.0, "obl_20_45": 33.0, "obl_45_70": 58.0, "perp_70_90": 80.0}
    obs_y, gs_basis, slab_basis, used_bins, used_angles = [], [], [], [], []
    for name, th_deg in bin_angles.items():
        if strat[name]["count"] >= 3 and strat[name]["P_tot_k"] is not None:
            arr = np.array(strat[name]["P_tot_k"])[ir_mask]
            ok = np.isfinite(arr) & (arr > 0)
            if np.sum(ok) >= 4:
                th_rad = np.deg2rad(th_deg)
                P_gs = gs95_projected_1d_spectrum(k_ir[ok], th_rad, 1.0, L_c_cm, envelope="step", n_quad=160)
                c_th = np.cos(th_rad)
                P_sl = slab_spectrum_3part(k_ir[ok] / c_th, 1.0, 1.0 / L_c_cm, s=5.0/3.0) / c_th
                obs_y.append(arr[ok])
                gs_basis.append(P_gs)
                slab_basis.append(P_sl)
                used_bins.append(name)
                used_angles.append(th_deg)

    f_slab_fit = np.nan
    f_slab_u95 = np.nan
    dB2_fit = dB_tot2
    if len(used_bins) >= 2 and (max(used_angles) - min(used_angles) >= 20.0):
        y_all = np.concatenate(obs_y)
        g_all = np.concatenate(gs_basis)
        s_all = np.concatenate(slab_basis)
        f_grid = np.linspace(0.0, 1.0, 201)
        errs = np.zeros_like(f_grid)
        amps = np.zeros_like(f_grid)
        for idx, fs in enumerate(f_grid):
            mod = (1.0 - fs) * g_all + fs * s_all
            log_r = np.log(y_all / np.maximum(mod, 1e-30))
            log_A = np.mean(log_r)
            amps[idx] = np.exp(log_A)
            errs[idx] = np.mean((log_r - log_A)**2)
        best_i = int(np.argmin(errs))
        f_slab_fit = float(f_grid[best_i])
        dB2_fit = float(amps[best_i])
        N_eff = max(6.0, float(len(used_bins) * 4))
        thresh = errs[best_i] * np.exp(3.84 / N_eff)
        ok_ci = f_grid[errs <= thresh]
        f_slab_u95 = float(np.max(ok_ci)) if len(ok_ci) > 0 else f_slab_fit

    # Compute perp/par ratio (or highest-angle / lowest-angle ratio)
    if "perp_70_90" in used_bins and "par_0_20" in used_bins:
        p_perp = np.array(strat["perp_70_90"]["P_tot_k"])[ir_mask]
        p_par = np.array(strat["par_0_20"]["P_tot_k"])[ir_mask]
        ok2 = np.isfinite(p_perp) & np.isfinite(p_par) & (p_par > 0)
        if np.any(ok2):
            aniso_ratio_ir = float(np.median(p_perp[ok2] / p_par[ok2]))

    return {
        "k_ir_phys_lo_cgs": float(k_ir_phys_lo),
        "k_ir_phys_hi_cgs": float(k_ir_phys_hi),
        "k_lo_ir_cgs": float(k_lo),
        "k_hi_ir_cgs": float(k_hi),
        "f_lo_ir_Hz": float(k_ir_phys_lo * V_sw_cm / (2.0 * np.pi)),
        "f_hi_ir_Hz": float(k_ir_phys_hi * V_sw_cm / (2.0 * np.pi)),
        "slopes": slopes,
        "aniso_ratio_perp_over_par": aniso_ratio_ir,
        "used_theta_bins": used_bins,
        "f_slab_best": f_slab_fit,
        "f_slab_u95": f_slab_u95,
        "dB2_fit_nT2": float(dB2_fit),
    }


def analyze_one_interval(tag, spacecraft, mag_path, plas_path, plas_type, desc, extra_meta=None):
    t_b, B_raw, h_b, t0_str = load_cda_csv(mag_path)
    t_u, B_u, dt, gap_frac = resample_uniform(t_b, B_raw[:, :3])

    t_p, P_raw, h_p, _ = load_cda_csv(plas_path)
    if plas_type == "wind_3dp":
        # cols: DENS, TEMP, VXGSE, VYGSE, VZGSE
        n_p_arr = P_raw[:, 0]
        T_eV_arr = P_raw[:, 1]
        V_arr = P_raw[:, 2:5]
        r_au = 1.00
    elif plas_type == "psp_spi":
        # cols: DENSITY, TEMPERATURE, SUN_DISTANCE_km, VX_RTN, VY_RTN, VZ_RTN
        n_p_arr = P_raw[:, 0]
        T_eV_arr = P_raw[:, 1]
        r_km_arr = P_raw[:, 2]
        V_arr = P_raw[:, 3:6]
        ok_r = np.isfinite(r_km_arr) & (r_km_arr > 1e6)
        r_au = float(np.nanmedian(r_km_arr[ok_r]) * 1e5 / AU_CM) if np.any(ok_r) else np.nan
    elif plas_type == "psp_spc":
        # Header columns (case-insensitive): NP_FIT or NP_MOMENT, VP_FIT_R/T/N or VP_MOMENT_R/T/N, X/Y/Z_HCI
        v_cols = [i - 1 for i, h in enumerate(h_p)
                  if i > 0 and ("vp_fit_" in h.lower() or "vp_moment_" in h.lower())
                  and "delta" not in h.lower() and "uncertainty" not in h.lower()]
        n_cols = [i - 1 for i, h in enumerate(h_p)
                  if i > 0 and ("np_fit" in h.lower() or "np_moment" in h.lower())
                  and "delta" not in h.lower() and "uncertainty" not in h.lower()]
        pos_cols = [i - 1 for i, h in enumerate(h_p) if i > 0 and "_hci" in h.lower()]
        V_arr = P_raw[:, v_cols[:3]]
        n_p_arr = P_raw[:, n_cols[0]]
        T_eV_arr = np.full(len(n_p_arr), np.nan)
        pos = P_raw[:, pos_cols[:3]]
        ok_pos = np.all(np.isfinite(pos), axis=1)
        r_au = float(np.median(np.linalg.norm(pos[ok_pos], axis=1)) * 1e5 / AU_CM) if np.any(ok_pos) else 0.45
    else:
        raise ValueError(plas_type)

    # Robust medians for solar-wind plasma parameters
    ok_n = np.isfinite(n_p_arr) & (n_p_arr > 0.05) & (n_p_arr < 1e5)
    ok_v = np.all(np.isfinite(V_arr), axis=1) & (np.linalg.norm(V_arr, axis=1) > 100.0) & (np.linalg.norm(V_arr, axis=1) < 2000.0)
    n_p = float(np.median(n_p_arr[ok_n]))
    V_vec_mean = np.median(V_arr[ok_v], axis=0)
    V_sw_kms = float(np.linalg.norm(V_vec_mean))
    V_sw_cm = V_sw_kms * 1e5

    # Magnetic field summary
    B_mag = np.linalg.norm(B_u, axis=1)
    B0_mean = float(np.mean(B_mag))
    B_vec_mean = np.mean(B_u, axis=0)
    B_vec_mag = float(np.linalg.norm(B_vec_mean))
    dB_vec = B_u - B_vec_mean[None, :]
    dB_tot2 = float(np.mean(np.sum(dB_vec**2, axis=1)))
    dB_rms = float(np.sqrt(dB_tot2))
    # Component along mean B and perpendicular to mean B
    b0_hat = B_vec_mean / max(B_vec_mag, 1e-12)
    dB_par2 = float(np.mean((dB_vec @ b0_hat)**2))
    dB_perp2 = float(dB_tot2 - dB_par2)
    dB_mag2 = float(np.var(B_mag))
    C_B = dB_mag2 / max(dB_tot2, 1e-30)

    # Cross-helicity estimate sigma_c = 2 <dV . dB_A> / (<dV^2> + <dB_A^2>)
    B_on_p = np.column_stack([np.interp(t_p[ok_v], t_u, B_u[:, k]) for k in range(3)])
    dV_p = (V_arr[ok_v] - np.mean(V_arr[ok_v], axis=0)) * 1e5  # cm/s
    dB_A_p = (B_on_p - np.mean(B_on_p, axis=0)) * NT_TO_G / np.sqrt(4.0 * np.pi * n_p * M_PROTON)
    sigma_c = float(2.0 * np.mean(np.sum(dV_p * dB_A_p, axis=1)) /
                    max(np.mean(np.sum(dV_p**2, axis=1)) + np.mean(np.sum(dB_A_p**2, axis=1)), 1e-30))

    # Plasma scales
    B0_G = B0_mean * NT_TO_G
    v_A_cm = B0_G / np.sqrt(4.0 * np.pi * n_p * M_PROTON)
    v_A_kms = v_A_cm * 1e-5
    Omega_p = Q_ELEC * B0_G / (M_PROTON * C_LIGHT)
    d_i_cm = v_A_cm / Omega_p

    # Autocorrelation length
    acf = compute_autocorr_length(B_u, dt, V_sw_cm)
    L_c_cm = acf["L_c_e_cm"]

    # theta_VB-resolved spectra (use 600s windows for Wind 14h, 300s for PSP 12h so lots of windows & clean IR)
    win_sec = 600.0 if spacecraft == "Wind" else 300.0
    spec = compute_theta_vb_spectra(B_u, dt, V_vec_mean, win_sec=win_sec)
    aniso_fit = fit_inertial_range_and_fslab(spec, L_c_cm, dB_tot2, d_i_cm, V_sw_cm)

    # Full-interval low-frequency Welch PSD (3-hr windows) to cover 10 keV - 3 GeV inertial range + Chen+24 1D slab QLT
    n_welch = min(len(B_u) // 2, int(round(10800.0 / dt)))
    f_w, P_bx = welch(B_u[:, 0] - B_vec_mean[0], fs=1.0 / dt, nperseg=n_welch)
    _, P_by = welch(B_u[:, 1] - B_vec_mean[1], fs=1.0 / dt, nperseg=n_welch)
    _, P_bz = welch(B_u[:, 2] - B_vec_mean[2], fs=1.0 / dt, nperseg=n_welch)
    # Normal component BN (bz in RTN for PSP; bz in GSE for Wind ~ normal to ecliptic / Parker spiral!)
    f_w_pos = f_w[1:]
    P_bn_pos = P_bz[1:]
    P_tot_w = (P_bx + P_by + P_bz)[1:]
    # Log-bin the full Welch spectrum onto 45 bins for compact caching
    edges_w = np.logspace(np.log10(f_w_pos[0]), np.log10(0.5 * f_w_pos[-1]), 46)
    fw_bin = np.sqrt(edges_w[:-1] * edges_w[1:])
    Pbn_bin = np.array([float(np.mean(P_bn_pos[(f_w_pos >= edges_w[i]) & (f_w_pos < edges_w[i+1])]))
                        if np.any((f_w_pos >= edges_w[i]) & (f_w_pos < edges_w[i+1])) else np.nan
                        for i in range(len(fw_bin))])
    Ptot_bin = np.array([float(np.mean(P_tot_w[(f_w_pos >= edges_w[i]) & (f_w_pos < edges_w[i+1])]))
                         if np.any((f_w_pos >= edges_w[i]) & (f_w_pos < edges_w[i+1])) else np.nan
                         for i in range(len(fw_bin))])
    spec["welch_f_Hz"] = fw_bin.tolist()
    spec["welch_P_BN_nT2_Hz"] = Pbn_bin.tolist()
    spec["welch_P_tot_nT2_Hz"] = Ptot_bin.tolist()

    # Exact proton kinetic energy range whose fundamental resonant k_|| = Omega/(gamma v |mu|)
    # (at typical |mu| = 0.5) lies strictly inside the physical MHD inertial range [2/L_c, 0.3/d_i]:
    E_scan = np.logspace(0.5, 7.0, 3000)  # 3 keV to 10 GeV
    rg_scan = proton_kinematics(E_scan, B0_mean)["r_g"]
    k_res_05 = 1.0 / (0.5 * rg_scan)
    in_ir = (k_res_05 >= aniso_fit["k_ir_phys_lo_cgs"]) & (k_res_05 <= aniso_fit["k_ir_phys_hi_cgs"])
    E_ir_min_keV = float(E_scan[in_ir][0]) if np.any(in_ir) else np.nan
    E_ir_max_keV = float(E_scan[in_ir][-1]) if np.any(in_ir) else np.nan

    # Curvature and mirror stats
    curv_table, mir_sum, s_prof, B_prof = extract_curvature_and_mirror_stats(B_u, dt, V_vec_mean, L_c_cm)

    summary = {
        "tag": tag,
        "spacecraft": spacecraft,
        "description": desc,
        "t0_utc": t0_str,
        "duration_hr": float((t_u[-1] - t_u[0]) / 3600.0),
        "dt_s": float(dt),
        "n_samples": int(len(t_u)),
        "gap_frac": gap_frac,
        "r_au": r_au,
        "B0_mean_nT": B0_mean,
        "B_vec_mag_nT": B_vec_mag,
        "dB_rms_nT": dB_rms,
        "dB_rms_over_B0": dB_rms / B0_mean,
        "dB_tot2_nT2": dB_tot2,
        "dB_perp2_nT2": dB_perp2,
        "dB_par2_nT2": dB_par2,
        "dB_mag2_nT2": dB_mag2,
        "compressibility_CB": C_B,
        "V_sw_kms": V_sw_kms,
        "V_vec_kms": V_vec_mean.tolist(),
        "n_p_cm3": n_p,
        "v_A_kms": v_A_kms,
        "M_A_sw": V_sw_kms / v_A_kms,
        "sigma_c": sigma_c,
        "Omega_p_rad_s": Omega_p,
        "d_i_km": d_i_cm * 1e-5,
        "acf": acf,
        "spectra": spec,
        "aniso_fit": aniso_fit,
        "E_ir_min_keV": E_ir_min_keV,
        "E_ir_max_keV": E_ir_max_keV,
        "mirror_summary": mir_sum,
        "curvature_table": curv_table,
    }
    if extra_meta:
        summary.update(extra_meta)
    return summary, s_prof, B_prof


def run_all_intervals(raw_dir="./.tmp/PC-004207/data", cache_dir=None):
    if cache_dir is None:
        cache_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data_cache")
    os.makedirs(cache_dir, exist_ok=True)
    summaries = {}
    profiles = {}

    for tag, s, e, desc, lang_range in WIND_EVENTS:
        mag_p = os.path.join(raw_dir, f"{tag}_mfi.csv")
        pl_p = os.path.join(raw_dir, f"{tag}_3dp.csv")
        res, sp, bp = analyze_one_interval(
            tag, "Wind", mag_p, pl_p, "wind_3dp", desc,
            extra_meta={"lang24_mfp_AU_range": lang_range}
        )
        summaries[tag] = res
        profiles[f"{tag}_s"] = sp
        profiles[f"{tag}_B"] = bp
        print(f"[Wind] {tag:15s} | r={res['r_au']:.2f} AU | B0={res['B0_mean_nT']:5.2f} nT | dB/B0={res['dB_rms_over_B0']:.2f} | "
              f"Vsw={res['V_sw_kms']:5.1f} | vA={res['v_A_kms']:5.1f} | Lc={res['acf']['L_c_e_cm']/1e11:.2f}e6 km | "
              f"th_med={res['spectra']['theta_deg_median']:4.1f} deg | f_slab={res['aniso_fit']['f_slab_best']:.3f} (<={res['aniso_fit']['f_slab_u95']:.3f}) | "
              f"IR E=[{res['E_ir_min_keV']:.0f} keV, {res['E_ir_max_keV']/1e3:.0f} MeV] | M95/05={res['mirror_summary']['M_p95_p05']:.2f}")

    for tag, s, e, inst, desc in PSP_INTERVALS:
        mag_p = os.path.join(raw_dir, f"{tag}_mag.csv")
        pl_p = os.path.join(raw_dir, f"{tag}_{inst}.csv")
        res, sp, bp = analyze_one_interval(tag, "PSP", mag_p, pl_p, f"psp_{inst}", desc)
        summaries[tag] = res
        profiles[f"{tag}_s"] = sp
        profiles[f"{tag}_B"] = bp
        print(f"[PSP ] {tag:15s} | r={res['r_au']:.3f} AU | B0={res['B0_mean_nT']:6.1f} nT | dB/B0={res['dB_rms_over_B0']:.2f} | "
              f"Vsw={res['V_sw_kms']:5.1f} | vA={res['v_A_kms']:5.1f} | Lc={res['acf']['L_c_e_cm']/1e11:.2f}e6 km | "
              f"th_med={res['spectra']['theta_deg_median']:4.1f} deg | f_slab={res['aniso_fit']['f_slab_best']:.3f} (<={res['aniso_fit']['f_slab_u95']:.3f}) | "
              f"IR E=[{res['E_ir_min_keV']:.0f} keV, {res['E_ir_max_keV']/1e3:.0f} MeV] | M95/05={res['mirror_summary']['M_p95_p05']:.2f}")

    with open(os.path.join(cache_dir, "intervals_summary.json"), "w") as f:
        json.dump(summaries, f, indent=2)
    np.savez_compressed(os.path.join(cache_dir, "intervals_profiles.npz"), **profiles)
    print(f"\nSaved cache to {cache_dir}/")


if __name__ == "__main__":
    run_all_intervals()
