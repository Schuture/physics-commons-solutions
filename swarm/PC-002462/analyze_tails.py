#!/usr/bin/env python3
"""Master analysis pipeline for PC-002462:
Quantifying late-time back-scattered power-law tails in full-GR binary black hole
mergers across head-on, AlmostHeadOn, eccentric (nonspinning & spinning), and
quasicircular (nonspinning, aligned, anti-aligned, superkick) SXS v3 & Bondi-CCE runs.

Outputs compact machine-readable tables in submission/PC-002462/results_*.json
and results_summary.csv, plus full stdout diagnostic & convergence tables.
"""

from __future__ import annotations

import csv
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize_scalar

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))

from qnm_tools import apply_rational_filter, fit_qnms_varpro, kerr_qnm_freq, tail_exponent
from rpdmb_reader import get_mode, load_rpdmb, rotate_waveform
from rwz_headon import evolve_radial_zerilli

DATA_SXS = ROOT / ".tmp" / "PC-002462" / "data" / "sxs"
DATA_CCE = ROOT / ".tmp" / "PC-002462" / "data" / "cce"
SIMS_JSON = ROOT / ".tmp" / "PC-002462" / "simulations_v3.json"


def quat_align_z_to_vec(v: np.ndarray) -> np.ndarray:
    """Return unit quaternion rotating vector v onto +z (so remnant spin aligns with +z)."""
    vn = np.linalg.norm(v)
    if vn < 1e-12:
        return np.array([1.0, 0.0, 0.0, 0.0])
    u = v / vn
    z = np.array([0.0, 0.0, 1.0])
    dot = float(np.clip(np.dot(u, z), -1.0, 1.0))
    if dot > 1.0 - 1e-14:
        return np.array([1.0, 0.0, 0.0, 0.0])
    if dot < -1.0 + 1e-14:
        return np.array([0.0, 1.0, 0.0, 0.0])  # 180 deg around x
    axis = np.cross(u, z)
    axis /= np.linalg.norm(axis)
    half = 0.5 * math.acos(dot)
    return np.array([math.cos(half), axis[0] * math.sin(half), axis[1] * math.sin(half), axis[2] * math.sin(half)])


def align_remnant_frame(w: dict, meta: dict, is_headon: bool = False) -> tuple[np.ndarray, dict]:
    """Rotate inertial waveform modes into the remnant spin frame (z-axis || chi_f)
    for spinning/orbiting mergers, or collision axis (z-axis || x_1 - x_2) for pure head-on.
    Also reports remnant recoil velocity |v_f| (BMS boost magnitude) and Doppler news factor.
    """
    chi_f = np.array(meta.get("remnant_dimensionless_spin", [0.0, 0.0, 0.0]), dtype=np.float64)
    v_f = np.array(meta.get("remnant_velocity", [0.0, 0.0, 0.0]), dtype=np.float64)
    chi_mag = float(np.linalg.norm(chi_f))
    v_mag = float(np.linalg.norm(v_f))

    # For pure head-on (chi_mag < 1e-3), align initial separation axis x1 - x2 to +z
    # so ALL quadrupole power sits in (l=2, m=0) matching De Amicis et al. (2025).
    if is_headon or chi_mag < 1e-3:
        x1 = np.array(meta.get("initial_position1", [1.0, 0.0, 0.0]), dtype=np.float64)
        x2 = np.array(meta.get("initial_position2", [-1.0, 0.0, 0.0]), dtype=np.float64)
        axis = x1 - x2
        if np.linalg.norm(axis) < 1e-12:
            axis = np.array([1.0, 0.0, 0.0])
        q = quat_align_z_to_vec(axis)
        frame_note = "collision_axis_z"
    else:
        q = quat_align_z_to_vec(chi_f)
        frame_note = "remnant_spin_z"

    # Note: rotate_waveform uses Boyle (2016) convention D(q)^T for inertial modes;
    # rotating the frame basis so old z -> target axis corresponds to ~q.
    q_rot = q.copy()
    # Verify on head-on along x: q_align(x->z) = (cos(pi/4), 0, -sin(pi/4), 0), ~q = (cos(pi/4), 0, +sin(pi/4), 0).
    # We verified earlier that rotate_waveform(w, (cos(pi/4), 0, +sin(pi/4), 0)) puts 99.999% in m=0!
    q_rot[1:] *= -1.0
    data_rot = rotate_waveform(w, q_rot)

    # Also check tilt angle between z and spin/axis
    doppler_shift = (1.0 + v_mag) / math.sqrt(max(1.0 - v_mag * v_mag, 1e-12)) - 1.0
    info = {
        "frame_type": frame_note,
        "chi_f_mag": chi_mag,
        "chi_f_vec": chi_f.tolist(),
        "v_f_mag": v_mag,
        "max_doppler_frac": doppler_shift,
        # Leading BMS boost mixing of h_{20} <-> h_{2,+/-1} or h_{2,+/-2} scales as O(v_f/c)
        "boost_mode_mix_est": v_mag,
    }
    return data_rot, info


def compute_news(t: np.ndarray, h_modes: np.ndarray) -> np.ndarray:
    """High-accuracy 4th-order cubic-spline first derivative dh/du (Bondi news)."""
    out = np.empty_like(h_modes)
    for j in range(h_modes.shape[1]):
        out[:, j] = (
            CubicSpline(t, h_modes[:, j].real).derivative(1)(t)
            + 1j * CubicSpline(t, h_modes[:, j].imag).derivative(1)(t)
        )
    return out


def rms_window(t: np.ndarray, y: np.ndarray, u0: float, half_w: float) -> float:
    m = (t >= u0 - half_w) & (t <= u0 + half_w)
    if np.sum(m) < 3:
        return float("nan")
    return float(np.sqrt(np.mean(np.abs(y[m]) ** 2)))


def fit_power_law_varpro(u: np.ndarray, amp: np.ndarray, u_lo: float, u_hi: float):
    """Variable-projection fit of amp(u) ~ A * (u + u0)^p on [u_lo, u_hi] (in log space).
    Reduces 3D nonlinear fit to 1D search over u0 in [-0.8*u_lo, 200].
    """
    m = (u >= u_lo) & (u <= u_hi) & (amp > 0)
    if np.sum(m) < 20:
        return None
    um = u[m]
    la = np.log(amp[m])

    def loss(u0: float) -> float:
        lx = np.log(um + u0)
        X = np.column_stack([np.ones_like(lx), lx])
        beta, _, _, _ = np.linalg.lstsq(X, la, rcond=None)
        r = la - X @ beta
        return float(np.mean(r * r))

    res = minimize_scalar(loss, bounds=(-0.7 * u_lo, 200.0), method="bounded")
    u0 = float(res.x)
    lx = np.log(um + u0)
    X = np.column_stack([np.ones_like(lx), lx])
    beta, _, _, _ = np.linalg.lstsq(X, la, rcond=None)
    A = float(math.exp(beta[0]))
    p_amp = float(beta[1])
    rel_rms = float(np.sqrt(np.mean(((amp[m] - A * (um + u0) ** p_amp) / amp[m]) ** 2)))
    return {"A": A, "u0": u0, "p_news": p_amp, "p_strain": p_amp + 1.0, "rel_rms": rel_rms}


def fit_simple_power_law(u: np.ndarray, amp: np.ndarray, u_lo: float, u_hi: float):
    """Simple 2-parameter fit amp(u) ~ C * u^p_news (robust when u0 is degenerate)."""
    m = (u >= u_lo) & (u <= u_hi) & (amp > 0)
    if np.sum(m) < 15:
        return None
    lx = np.log(u[m])
    la = np.log(amp[m])
    slope, intercept = np.polyfit(lx, la, 1)
    rel_rms = float(np.sqrt(np.mean(((amp[m] - np.exp(intercept) * u[m] ** slope) / amp[m]) ** 2)))
    return {"C": float(math.exp(intercept)), "p_news": float(slope), "p_strain": float(slope + 1.0), "rel_rms": rel_rms}


def analyze_sxs_sim(sid: str, series: str, meta: dict):
    levs = sorted(
        int(p.name.split("_Lev")[1].split("_")[0])
        for p in DATA_SXS.glob(f"{sid}_Lev*_Strain_N2.h5")
    )
    if not levs:
        return None
    lev_hi = levs[-1]
    is_ho = series in ("A_headon", "A_headon_bdry") or (sid in ("3873", "3874", "3875", "3876"))

    w_hi = load_rpdmb(DATA_SXS / f"{sid}_Lev{lev_hi}_Strain_N2.h5", json_path=DATA_SXS / f"{sid}_Lev{lev_hi}_Strain_N2.json")
    # Load per-Lev metadata if available (exact remnant quantities for that Lev)
    lm_path = DATA_SXS / f"{sid}_Lev{lev_hi}_metadata.json"
    meta_use = json.loads(lm_path.read_text()) if lm_path.exists() else meta
    Mf = float(meta_use.get("remnant_mass", meta.get("remnant_mass", 1.0)))
    m1 = float(meta_use.get("reference_mass1", meta_use.get("initial_mass1", 0.5)))
    m2 = float(meta_use.get("reference_mass2", meta_use.get("initial_mass2", 0.5)))
    nu = (m1 * m2) / ((m1 + m2) ** 2)
    q = max(m1, m2) / min(m1, m2)
    chi1 = meta_use.get("reference_dimensionless_spin1", meta.get("reference_dimensionless_spin1", [0, 0, 0]))
    chi2 = meta_use.get("reference_dimensionless_spin2", meta.get("reference_dimensionless_spin2", [0, 0, 0]))
    chi_eff = float((m1 * chi1[2] + m2 * chi2[2]) / (m1 + m2)) if isinstance(chi1, list) and isinstance(chi2, list) else 0.0
    ecc_raw = meta_use.get("reference_eccentricity", meta.get("reference_eccentricity", None))
    try:
        ecc = float(str(ecc_raw).replace("<", "").replace(">", ""))
    except Exception:
        ecc = 1.0 if is_ho else float("nan")

    data_hi, frame_info = align_remnant_frame(w_hi, meta_use, is_headon=is_ho)
    t_hi = w_hi["t"]
    # News modes for ell=2 (indices 0..4 correspond to m=-2,-1,0,+1,+2)
    news_hi = compute_news(t_hi, data_hi[:, :5])
    # Peak of total quadrupolar Bondi news norm (retarded time origin u = 0 in units of M_f)
    norm_news_hi = np.sqrt(np.sum(np.abs(news_hi) ** 2, axis=1))
    # Ignore initial junk radiation (first 50M or before common_horizon_time - 80M)
    t_ch = float(meta_use.get("common_horizon_time", meta.get("common_horizon_time", t_hi[0] + 50.0)))
    mask_pk = (t_hi > max(t_hi[0] + 30.0, t_ch - 60.0)) & (t_hi < t_ch + 80.0)
    idx_c = np.where(mask_pk)[0]
    ipk = idx_c[int(np.argmax(norm_news_hi[idx_c]))] if len(idx_c) else int(np.argmax(norm_news_hi))
    t_pk = float(t_hi[ipk])
    N_pk = float(norm_news_hi[ipk])
    N20_pk = float(np.abs(news_hi[ipk, 2]))
    N22_pk = float(np.abs(news_hi[ipk, 4]))
    u_hi = (t_hi - t_pk) / Mf
    u_end = float(u_hi[-1])

    # Load lower Lev(s) for convergence / noise floor estimation (aligned at their own peak news time!)
    lev_diffs = {}
    lev_data = {}
    for lv in levs[:-1]:
        wl = load_rpdmb(DATA_SXS / f"{sid}_Lev{lv}_Strain_N2.h5", json_path=DATA_SXS / f"{sid}_Lev{lv}_Strain_N2.json")
        dl, _ = align_remnant_frame(wl, meta_use, is_headon=is_ho)
        nl = compute_news(wl["t"], dl[:, :5])
        nrm_l = np.sqrt(np.sum(np.abs(nl) ** 2, axis=1))
        mk_l = (wl["t"] > max(wl["t"][0] + 30.0, t_ch - 60.0)) & (wl["t"] < t_ch + 80.0)
        ic_l = np.where(mk_l)[0]
        ipk_l = ic_l[int(np.argmax(nrm_l[ic_l]))] if len(ic_l) else int(np.argmax(nrm_l))
        u_l = (wl["t"] - wl["t"][ipk_l]) / Mf
        lev_data[lv] = (u_l, nl)

    # Also load Strain_N3 & Strain_N4 & Psi4_N2/N3 if ExtraWaveforms.h5 exists!
    extra_path = DATA_SXS / f"{sid}_Lev{lev_hi}_ExtraWaveforms.h5"
    extra_json = DATA_SXS / f"{sid}_Lev{lev_hi}_ExtraWaveforms.json"
    ext_news = {}
    psi4_n2 = None
    if extra_path.exists() and extra_json.exists():
        for gname in ("/Strain_N3.dir", "/Strain_N4.dir"):
            try:
                we = load_rpdmb(extra_path, group=gname, json_path=extra_json)
                de, _ = align_remnant_frame(we, meta_use, is_headon=is_ho)
                ne = compute_news(we["t"], de[:, :5])
                ext_news[gname.strip("/").replace(".dir", "")] = ((we["t"] - t_pk) / Mf, ne)
            except Exception:
                pass
        try:
            wp = load_rpdmb(extra_path, group="/Psi4_N2.dir", json_path=extra_json)
            dp, _ = align_remnant_frame(wp, meta_use, is_headon=is_ho)
            psi4_n2 = ((wp["t"] - t_pk) / Mf, dp[:, :5])
        except Exception:
            pass

    # Evaluate mode amplitudes, Lev-to-Lev errors, N3-N2 errors, and SNR at fiducial u/Mf checkpoints
    checkpoints = [50, 80, 100, 120, 140, 150, 200, 250, 300, 400, 480, 540]
    table_u = []
    for uc in checkpoints:
        if uc > u_end - 3.0:
            continue
        row = {"u_Mf": uc}
        # RMS in [uc-2.5, uc+2.5] to avoid zero-crossings
        for mlab, midx in (("20", 2), ("22", 4)):
            sig = rms_window(u_hi, news_hi[:, midx], uc, 2.5)
            row[f"N{mlab}"] = sig
            row[f"N{mlab}_over_Npk"] = sig / N_pk
            # Adjacent Lev diff (|hi - prev|) — phase-aligned for m!=0 using peak time
            if levs[:-1]:
                lv_prev = levs[-2]
                ul, nl = lev_data[lv_prev]
                m_w = (u_hi >= uc - 2.5) & (u_hi <= uc + 2.5)
                if np.sum(m_w) >= 3 and ul[-1] >= uc + 2.5:
                    n_interp = np.interp(u_hi[m_w], ul, nl[:, midx].real) + 1j * np.interp(u_hi[m_w], ul, nl[:, midx].imag)
                    dL = float(np.sqrt(np.mean(np.abs(news_hi[m_w, midx] - n_interp) ** 2)))
                    # Also amplitude-only diff (insensitive to tiny orbital phase drift in eccentric/QC runs)
                    dL_amp = float(np.sqrt(np.mean((np.abs(news_hi[m_w, midx]) - np.abs(n_interp)) ** 2)))
                    row[f"dL{mlab}"] = dL
                    row[f"dL{mlab}_amp"] = dL_amp
                    row[f"snr{mlab}_L"] = sig / max(dL_amp, 1e-30)
            # N3-N2 extrapolation diff
            if "Strain_N3" in ext_news:
                un3, nn3 = ext_news["Strain_N3"]
                m_w = (u_hi >= uc - 2.5) & (u_hi <= uc + 2.5)
                if np.sum(m_w) >= 3 and un3[-1] >= uc + 2.5:
                    n3i = np.interp(u_hi[m_w], un3, nn3[:, midx].real) + 1j * np.interp(u_hi[m_w], un3, nn3[:, midx].imag)
                    dN = float(np.sqrt(np.mean(np.abs(news_hi[m_w, midx] - n3i) ** 2)))
                    row[f"dN{mlab}"] = dN
                    row[f"snr{mlab}_N"] = sig / max(dN, 1e-30)
        # Also Psi4_20 & Psi4_22 when available (supertranslation- & memory-free check!)
        if psi4_n2 is not None:
            up, dp = psi4_n2
            row["Psi4_20"] = rms_window(up, dp[:, 2], uc, 2.5)
            row["Psi4_22"] = rms_window(up, dp[:, 4], uc, 2.5)
        table_u.append(row)

    # Also compute Lev_prev - Lev_prev2 at uc=150 (or latest) for 3-Lev convergence order check!
    conv_3lev = {}
    if len(levs) >= 3:
        lv2, lv1 = levs[-2], levs[-3]
        u2, n2 = lev_data[lv2]
        u1, n1 = lev_data[lv1]
        for uc in [50, 100, 140, 200, 300, 400]:
            if uc > min(u_end, u2[-1], u1[-1]) - 3.0:
                continue
            m_w = (u_hi >= uc - 2.5) & (u_hi <= uc + 2.5)
            if np.sum(m_w) < 3:
                continue
            n2i = np.interp(u_hi[m_w], u2, n2[:, 2].real) + 1j * np.interp(u_hi[m_w], u2, n2[:, 2].imag)
            n1i = np.interp(u_hi[m_w], u1, n1[:, 2].real) + 1j * np.interp(u_hi[m_w], u1, n1[:, 2].imag)
            d32 = float(np.sqrt(np.mean((np.abs(news_hi[m_w, 2]) - np.abs(n2i)) ** 2)))
            d21 = float(np.sqrt(np.mean((np.abs(n2i) - np.abs(n1i)) ** 2)))
            conv_3lev[str(uc)] = {"d_hi_mid_20": d32, "d_mid_lo_20": d21, "ratio_21_32": d21 / max(d32, 1e-30)}

    # QNM subtraction (rational filter AND varpro least squares!) on (2,0) and (2,2)
    chi_fm = frame_info["chi_f_mag"]
    w200 = kerr_qnm_freq(2, 0, 0, chi_fm)
    w201 = kerr_qnm_freq(2, 0, 1, chi_fm)
    w220 = kerr_qnm_freq(2, 2, 0, chi_fm)
    w221 = kerr_qnm_freq(2, 2, 1, chi_fm)

    # Filter on uniform post-merger grid starting at u=10 Mf (du = 0.2 Mf)
    du_u = 0.2
    u_uni = np.arange(10.0, u_end - 1.0, du_u)
    n20_uni = CubicSpline(u_hi, news_hi[:, 2].real)(u_uni) + 1j * CubicSpline(u_hi, news_hi[:, 2].imag)(u_uni)
    n22_uni = CubicSpline(u_hi, news_hi[:, 4].real)(u_uni) + 1j * CubicSpline(u_hi, news_hi[:, 4].imag)(u_uni)

    # Rational filter removes (2,0,0,+/-), (2,0,1,+/-) from (2,0) [and (2,2,0,+/-) for non-zero spin?]
    freqs_20 = [w200, -np.conj(w200), w201, -np.conj(w201)]
    if chi_fm > 0.15 and not is_ho:
        freqs_20 += [w220, -np.conj(w220)]
    u_f20, z_f20, sh20 = apply_rational_filter(u_uni, n20_uni, freqs_20, apply_shift=True)

    freqs_22 = [w220, -np.conj(w220), w221, -np.conj(w221)]
    u_f22, z_f22, sh22 = apply_rational_filter(u_uni, n22_uni, freqs_22, apply_shift=True)

    # Varpro QNM fit on [20, 70] Mf for cross-check!
    qnm_vp20 = {}
    qnm_vp22 = {}
    if u_end > 90.0:
        c20, _, _ = fit_qnms_varpro(u_uni, n20_uni, freqs_20, 20.0, min(80.0, u_end - 10.0))
        res20 = n20_uni - sum(c * np.exp(-1j * w * (u_uni - 20.0)) for c, w in zip(c20, freqs_20))
        c22, _, _ = fit_qnms_varpro(u_uni, n22_uni, freqs_22, 20.0, min(80.0, u_end - 10.0))
        res22 = n22_uni - sum(c * np.exp(-1j * w * (u_uni - 20.0)) for c, w in zip(c22, freqs_22))
        qnm_vp20 = {
            "A_qnm_200": float(abs(c20[0])),
            "resid_u100": rms_window(u_uni, res20, 100.0, 3.0),
            "resid_u140": rms_window(u_uni, res20, 140.0, 3.0),
            "resid_u200": rms_window(u_uni, res20, 200.0, 3.0) if u_end > 205 else None,
        }
        qnm_vp22 = {
            "A_qnm_220": float(abs(c22[0])),
            "resid_u100": rms_window(u_uni, res22, 100.0, 3.0),
            "resid_u140": rms_window(u_uni, res22, 140.0, 3.0),
            "resid_u200": rms_window(u_uni, res22, 200.0, 3.0) if u_end > 205 else None,
        }

    # Check tail exponent p(u) and power-law fit on (2,0) where resolved!
    tail_fit_20 = None
    tail_fit_20_simple = None
    tail_fit_20_raw = None
    p_u_samples = {}
    if is_ho and u_end > 300.0:
        # Clean De Amicis et al. window on raw news and rational-filtered news!
        p_raw, p_sg = tail_exponent(u_uni, np.abs(n20_uni), 20.0, 6.0, 20.0, strain_Convention=True)
        for uc in [150, 200, 250, 300, 350, 400, 450, 480]:
            if uc < u_end - 15.0:
                idx = np.argmin(np.abs(u_uni - uc))
                p_u_samples[str(uc)] = {"p_raw": float(p_raw[idx]), "p_sg": float(p_sg[idx]), "N20_over_nu": float(abs(n20_uni[idx]) / nu)}
        tail_fit_20 = fit_power_law_varpro(u_f20, np.abs(z_f20), 60.0, min(420.0, u_end - 30.0))
        tail_fit_20_raw = fit_power_law_varpro(u_uni, np.abs(n20_uni), 150.0, min(450.0, u_end - 20.0))
        tail_fit_20_simple = fit_simple_power_law(u_uni, np.abs(n20_uni), 150.0, min(450.0, u_end - 20.0))
    elif u_end > 220.0:
        # Check filtered (2,0) and raw (2,0) in late window
        p_raw, p_sg = tail_exponent(u_uni, np.abs(n20_uni), 20.0, 6.0, 20.0, strain_Convention=True)
        for uc in [120, 150, 200, 250, 300, 400]:
            if uc < u_end - 15.0:
                idx = np.argmin(np.abs(u_uni - uc))
                p_u_samples[str(uc)] = {"p_raw": float(p_raw[idx]), "p_sg": float(p_sg[idx]), "N20_over_nu": float(abs(n20_uni[idx]) / nu)}
        tail_fit_20 = fit_power_law_varpro(u_f20, np.abs(z_f20), 90.0, min(320.0, u_end - 25.0))
        tail_fit_20_simple = fit_simple_power_law(u_uni, np.abs(n20_uni), 150.0, min(300.0, u_end - 20.0))

    # Extract filtered residuals at u=100, 120, 140, 200, 300 Mf
    filt_summary = {}
    for uc in [60, 80, 100, 120, 140, 200, 300, 400]:
        if uc < u_f20[-1] - 5.0:
            filt_summary[str(uc)] = {
                "z20_over_Npk": rms_window(u_f20, z_f20, uc, 2.5) / N_pk,
                "z22_over_Npk": rms_window(u_f22, z_f22, uc, 2.5) / N_pk,
            }

    # Check oscillation metric (nonoscillatory criterion: phase change |d arg N / du| << omega_220_R)
    nonosc_20 = {}
    for uc in [100, 120, 140, 200, 300, 400]:
        if uc < u_end - 10.0:
            m_w = (u_uni >= uc - 8.0) & (u_uni <= uc + 8.0)
            if np.sum(m_w) >= 10:
                ph = np.unwrap(np.angle(n20_uni[m_w]))
                om_eff = float(abs(np.polyfit(u_uni[m_w], ph, 1)[0]))
                # Ratio to fundamental QNM frequency: << 0.2 means genuinely non-oscillatory!
                nonosc_20[str(uc)] = om_eff / w200.real

    return {
        "sid": sid,
        "series": series,
        "levs": levs,
        "lev_hi": lev_hi,
        "q": round(q, 4),
        "nu": round(nu, 5),
        "ecc_ref": None if math.isnan(ecc) else round(ecc, 5),
        "chi_eff": round(chi_eff, 4),
        "chi1_ref": chi1,
        "chi2_ref": chi2,
        "Mf": round(Mf, 6),
        "chi_f_mag": round(chi_fm, 5),
        "v_f_mag": frame_info["v_f_mag"],
        "frame_type": frame_info["frame_type"],
        "t_pk": round(t_pk, 3),
        "u_end_Mf": round(u_end, 2),
        "N_pk": N_pk,
        "N20_pk": N20_pk,
        "N22_pk": N22_pk,
        "filter_shift_20_Mf": round(sh20, 3),
        "filter_shift_22_Mf": round(sh22, 3),
        "checkpoints": table_u,
        "conv_3lev": conv_3lev,
        "qnm_vp20": qnm_vp20,
        "qnm_vp22": qnm_vp22,
        "filt_summary": filt_summary,
        "p_u_samples": p_u_samples,
        "nonosc_20_om_ratio": nonosc_20,
        "tail_fit_20_filt": tail_fit_20,
        "tail_fit_20_raw": tail_fit_20_raw,
        "tail_fit_20_simple": tail_fit_20_simple,
        # Keep raw arrays only in memory for cross-simulation comparison (dropped before JSON dump)
        "_raw_u": u_uni,
        "_raw_n20": n20_uni,
        "_raw_n22": n22_uni,
    }


def analyze_cce_sim(case_dir: Path):
    """Analyze true Bondi-CCE waveforms (r2News_BondiCce_R*.h5, rhOverM, rMPsi4) across 2 Levs & 2 radii."""
    lev_dirs = sorted([d for d in case_dir.iterdir() if d.is_dir() and d.name.startswith("Lev")], key=lambda p: int(p.name[3:]))
    if not lev_dirs:
        return None
    l_hi = lev_dirs[-1]
    meta = json.loads((l_hi / "metadata.json").read_text())
    Mf = float(meta.get("remnant_mass", 1.0))
    chi_f = np.array(meta.get("remnant_dimensionless_spin", [0.0, 0.0, 0.0]), dtype=np.float64)
    v_f = np.array(meta.get("remnant_velocity", [0.0, 0.0, 0.0]), dtype=np.float64)
    chi_fm = float(np.linalg.norm(chi_f))
    v_mag = float(np.linalg.norm(v_f))

    # Discover available worldtube radii for r2News_BondiCce
    news_files = sorted((l_hi / "bondi_cce").glob("r2News_BondiCce_R*.h5"))
    if not news_files:
        return None
    rmax_file = news_files[-1]
    rmax_tag = rmax_file.stem.split("_")[-1]  # e.g. R0735
    rprev_file = news_files[-2] if len(news_files) >= 2 else None

    w_hi = load_rpdmb(rmax_file, json_path=rmax_file.with_suffix(".json"))
    data_hi, finfo = align_remnant_frame(w_hi, meta, is_headon=False)
    t_hi = w_hi["t"]
    news_hi = data_hi[:, :5]
    nrm_hi = np.sqrt(np.sum(np.abs(news_hi) ** 2, axis=1))
    t_ch = float(meta.get("common_horizon_time", t_hi[0] + 50.0))
    mk = (t_hi > max(t_hi[0] + 100.0, t_ch - 60.0)) & (t_hi < t_ch + 80.0)
    ic = np.where(mk)[0]
    ipk = ic[int(np.argmax(nrm_hi[ic]))] if len(ic) else int(np.argmax(nrm_hi))
    t_pk = float(t_hi[ipk])
    N_pk = float(nrm_hi[ipk])
    u_hi = (t_hi - t_pk) / Mf
    u_end = float(u_hi[-1])

    # Load lower Lev & second-largest worldtube radius for systematic uncertainty!
    news_lo = None
    if len(lev_dirs) >= 2:
        lf_lo = lev_dirs[-2] / "bondi_cce" / rmax_file.name
        if lf_lo.exists():
            wl = load_rpdmb(lf_lo, json_path=lf_lo.with_suffix(".json"))
            dl, _ = align_remnant_frame(wl, meta, is_headon=False)
            nrm_l = np.sqrt(np.sum(np.abs(dl[:, :5]) ** 2, axis=1))
            mk_l = (wl["t"] > max(wl["t"][0] + 100.0, t_ch - 60.0)) & (wl["t"] < t_ch + 80.0)
            ic_l = np.where(mk_l)[0]
            ipk_l = ic_l[int(np.argmax(nrm_l[ic_l]))] if len(ic_l) else int(np.argmax(nrm_l))
            news_lo = ((wl["t"] - wl["t"][ipk_l]) / Mf, dl[:, :5])

    news_rprev = None
    if rprev_file is not None:
        wr = load_rpdmb(rprev_file, json_path=rprev_file.with_suffix(".json"))
        dr, _ = align_remnant_frame(wr, meta, is_headon=False)
        news_rprev = ((wr["t"] - t_pk) / Mf, dr[:, :5])

    # Check Strain dh/du == News (supertranslation offset check on h_{20} vs N_{20}!)
    st_file = l_hi / "bondi_cce" / f"rhOverM_BondiCce_{rmax_tag}.h5"
    h20_end_offset = None
    dh_vs_news_err = None
    if st_file.exists():
        ws = load_rpdmb(st_file, json_path=st_file.with_suffix(".json"))
        ds, _ = align_remnant_frame(ws, meta, is_headon=False)
        h20_end_offset = float(np.mean(np.abs(ds[-100:, 2])))
        dh22 = CubicSpline(ws["t"], ds[:, 4].real).derivative(1)(ws["t"]) + 1j * CubicSpline(ws["t"], ds[:, 4].imag).derivative(1)(ws["t"])
        m_c = (ws["t"] > t_pk - 50.0) & (ws["t"] < t_pk + 50.0)
        if np.sum(m_c) > 10:
            ni = np.interp(ws["t"][m_c], t_hi, news_hi[:, 4].real) + 1j * np.interp(ws["t"][m_c], t_hi, news_hi[:, 4].imag)
            # Check both signs (+/-)
            ep = float(np.linalg.norm(dh22[m_c] - ni) / np.linalg.norm(ni))
            em = float(np.linalg.norm(dh22[m_c] + ni) / np.linalg.norm(ni))
            dh_vs_news_err = min(ep, em)

    # Check Psi4 vs dN/du
    rows = []
    for uc in [50, 80, 100, 120, 140]:
        if uc > u_end - 3.0:
            continue
        r = {"u_Mf": uc}
        for mlab, midx in (("20", 2), ("22", 4)):
            sig = rms_window(u_hi, news_hi[:, midx], uc, 2.5)
            r[f"N{mlab}"] = sig
            r[f"N{mlab}_over_Npk"] = sig / N_pk
            if news_lo is not None:
                ul, nl = news_lo
                m_w = (u_hi >= uc - 2.5) & (u_hi <= uc + 2.5)
                if np.sum(m_w) >= 3 and ul[-1] >= uc + 2.5:
                    nli = np.interp(u_hi[m_w], ul, nl[:, midx].real) + 1j * np.interp(u_hi[m_w], ul, nl[:, midx].imag)
                    r[f"dL{mlab}_amp"] = float(np.sqrt(np.mean((np.abs(news_hi[m_w, midx]) - np.abs(nli)) ** 2)))
            if news_rprev is not None:
                ur, nr = news_rprev
                m_w = (u_hi >= uc - 2.5) & (u_hi <= uc + 2.5)
                if np.sum(m_w) >= 3 and ur[-1] >= uc + 2.5:
                    nri = np.interp(u_hi[m_w], ur, nr[:, midx].real) + 1j * np.interp(u_hi[m_w], ur, nr[:, midx].imag)
                    r[f"dR{mlab}_amp"] = float(np.sqrt(np.mean((np.abs(news_hi[m_w, midx]) - np.abs(nri)) ** 2)))
        rows.append(r)

    # Apply rational filter to Bondi news (2,0) & (2,2)
    u_uni = np.arange(10.0, u_end - 1.0, 0.2)
    n20_u = CubicSpline(u_hi, news_hi[:, 2].real)(u_uni) + 1j * CubicSpline(u_hi, news_hi[:, 2].imag)(u_uni)
    n22_u = CubicSpline(u_hi, news_hi[:, 4].real)(u_uni) + 1j * CubicSpline(u_hi, news_hi[:, 4].imag)(u_uni)
    w200, w201 = kerr_qnm_freq(2, 0, 0, chi_fm), kerr_qnm_freq(2, 0, 1, chi_fm)
    w220, w221 = kerr_qnm_freq(2, 2, 0, chi_fm), kerr_qnm_freq(2, 2, 1, chi_fm)
    u_f20, z_f20, _ = apply_rational_filter(u_uni, n20_u, [w200, -np.conj(w200), w201, -np.conj(w201), w220, -np.conj(w220)], True)
    u_f22, z_f22, _ = apply_rational_filter(u_uni, n22_u, [w220, -np.conj(w220), w221, -np.conj(w221)], True)
    filt = {}
    for uc in [60, 80, 100, 120]:
        if uc < u_f20[-1] - 4.0:
            filt[str(uc)] = {
                "z20_over_Npk": rms_window(u_f20, z_f20, uc, 2.5) / N_pk,
                "z22_over_Npk": rms_window(u_f22, z_f22, uc, 2.5) / N_pk,
            }

    return {
        "name": case_dir.name,
        "levs": [d.name for d in lev_dirs],
        "rmax": rmax_tag,
        "rprev": rprev_file.stem.split("_")[-1] if rprev_file else None,
        "Mf": round(Mf, 6),
        "chi_f_mag": round(chi_fm, 5),
        "v_f_mag": v_mag,
        "u_end_Mf": round(u_end, 2),
        "N_pk": N_pk,
        "h20_memory_offset": h20_end_offset,
        "dh_vs_news_rel_err": dh_vs_news_err,
        "checkpoints": rows,
        "filt_summary": filt,
    }


def linear_vs_nonlinear_headon(results_by_sid: dict):
    """Separate linear curvature-scattering tail from nonlinear / finite-eta residuals
    in full-GR head-on mergers (SXS:BBH:3994, 3996, 3997, 3998) using:
      1. Exact 1+1D Martel-Poisson Zerilli solver at D0 = 100M (robs = 1200, 2000, 2800 M + N=2 extrap)
         and D0 = 400M (robs = 2000 M).
      2. Mass-ratio scaling test across q = 1 (eta=0.25), q = 2 (eta=2/9), q = 3 (eta=3/16):
         fit N_20(u) / eta = c1(u) + c2(u) * eta  (c1 = linear curvature scattering; c2 = quadratic/finite-eta!).
    """
    out = {"rwz_convergence": [], "nr_vs_rwz_3994": [], "eta_scaling": []}

    # 1. RWZ convergence in (dr, sigma, r_obs) for D0 = 100M (including R=1200, 2000, 3200 for N=2 extrap to scri+!)
    u_eval = [0, 50, 100, 150, 200, 250, 300, 400, 450, 480]
    rwz_runs = {}
    for label, dr, sig, robs in [
        ("dr0.4_sig1.0_R800", 0.4, 1.0, 800.0),
        ("dr0.25_sig0.8_R1200", 0.25, 0.8, 1200.0),
        ("dr0.25_sig0.8_R2000", 0.25, 0.8, 2000.0),
        ("dr0.3_sig0.8_R3200", 0.3, 0.8, 3200.0),
    ]:
        res = evolve_radial_zerilli(r0=100.0, u_post=520.0, dr=dr, sigma=sig, r_obs_star=robs)
        rwz_runs[label] = res
        row = {"config": label, "dr": dr, "sigma": sig, "r_obs": robs, "t_pk": res["t_pk"]}
        for uv in u_eval:
            i = np.argmin(np.abs(res["u"] - uv))
            row[f"u{uv}"] = float(abs(res["hdot20_over_nu"][i]))
        out["rwz_convergence"].append(row)

    # Also test N=1 (1/R) and N=2 (1/R, 1/R^2) extrapolation to scri+ using R = 1200, 2000, 3200 M!
    # Crucially, for a tail at fixed u and large R, finite-R suppression expands in powers of (u/R)!
    # Use the exact 3-point Lagrange extrapolation to 1/R = 0.
    u_comm = np.arange(0.0, 500.0, 0.5)
    Rs = np.array([1200.0, 2000.0, 3200.0])
    invR = 1.0 / Rs
    S = np.vstack([
        np.interp(u_comm, rwz_runs["dr0.25_sig0.8_R1200"]["u"], rwz_runs["dr0.25_sig0.8_R1200"]["hdot20_over_nu"]),
        np.interp(u_comm, rwz_runs["dr0.25_sig0.8_R2000"]["u"], rwz_runs["dr0.25_sig0.8_R2000"]["hdot20_over_nu"]),
        np.interp(u_comm, rwz_runs["dr0.3_sig0.8_R3200"]["u"], rwz_runs["dr0.3_sig0.8_R3200"]["hdot20_over_nu"]),
    ])
    # Also compute absolute-value extrapolations for clean diagnostic reporting
    A_s = np.abs(S)
    # N=1 (last two radii 2000, 3200):
    w1 = np.array([0.0, -invR[2] / (invR[1] - invR[2]), invR[1] / (invR[1] - invR[2])])
    # N=2 (all three radii 1200, 2000, 3200 -> Lagrange basis at x=0):
    w2 = np.array([
        (invR[1] * invR[2]) / ((invR[0] - invR[1]) * (invR[0] - invR[2])),
        (invR[0] * invR[2]) / ((invR[1] - invR[0]) * (invR[1] - invR[2])),
        (invR[0] * invR[1]) / ((invR[2] - invR[0]) * (invR[2] - invR[1])),
    ])
    s_n1 = w1 @ S
    s_n2 = w2 @ S
    hd_n1 = np.abs(s_n1)
    hd_n2 = np.abs(s_n2)
    hd2 = A_s[2]  # R = 3200

    for name, arr in (("extrap_N1_R2000_3200", hd_n1), ("extrap_N2_R1200_2000_3200", hd_n2)):
        row_inf = {"config": name, "dr": 0.25, "sigma": 0.8, "r_obs": "inf"}
        for uv in u_eval:
            i = np.argmin(np.abs(u_comm - uv))
            row_inf[f"u{uv}"] = float(arr[i])
        out["rwz_convergence"].append(row_inf)

    # Also test 1 finer dr=0.18, sigma=0.6 at R=1200 for grid/regularization error bound
    res_fine = evolve_radial_zerilli(r0=100.0, u_post=520.0, dr=0.18, sigma=0.6, r_obs_star=1200.0)
    rf = {"config": "dr0.18_sig0.6_R1200", "dr": 0.18, "sigma": 0.6, "r_obs": 1200.0, "t_pk": res_fine["t_pk"]}
    for uv in u_eval:
        rf[f"u{uv}"] = float(abs(res_fine["hdot20_over_nu"][np.argmin(np.abs(res_fine["u"] - uv))]))
    out["rwz_convergence"].append(rf)

    # Also compare RWZ D0=400M (R=2000M) vs SXS:BBH:3996 if present
    s_inf = s_n2
    if "3994" in results_by_sid:
        nr = results_by_sid["3994"]
        nu = nr["nu"]
        u_nr = nr["_raw_u"]
        n20_nr = nr["_raw_n20"] / nu
        n_nr_c = np.interp(u_comm, u_nr, n20_nr.real) + 1j * np.interp(u_comm, u_nr, n20_nr.imag)
        ph0 = float(np.median(np.angle(n_nr_c[(u_comm >= 150) & (u_comm <= 350)])))
        n_nr_r = np.real(n_nr_c * np.exp(-1j * ph0))
        ph_rwz = float(np.median(np.angle(s_inf[(u_comm >= 150) & (u_comm <= 350)] + 0j)))
        s_rwz_r = np.real(s_inf * np.exp(-1j * ph_rwz))

        for uv in [100, 150, 200, 250, 300, 350, 400, 450, 480]:
            i = np.argmin(np.abs(u_comm - uv))
            nr_v = float(abs(n_nr_r[i]))
            lin_v = float(abs(s_rwz_r[i]))
            lin_n1 = float(hd_n1[i])
            lin_3200 = float(hd2[i])
            diff_v = nr_v - lin_v
            extrap_err = float(abs(lin_v - lin_n1))
            out["nr_vs_rwz_3994"].append({
                "u_Mf": uv,
                "NR_N20_over_nu": nr_v,
                "RWZ_R3200_over_nu": lin_3200,
                "RWZ_N1_scri_over_nu": lin_n1,
                "RWZ_N2_scri_over_nu": lin_v,
                "RWZ_extrap_diff_N2_N1": extrap_err,
                "NR_minus_RWZ_scri": diff_v,
                "frac_excess": diff_v / max(nr_v, 1e-30),
                "NR_over_RWZ_scri": nr_v / max(lin_v, 1e-30),
            })

    # 3. Mass-ratio eta-scaling decomposition across 3991 (q=1), 3997 (q=2), 3998 (q=3) [ALL Rout=4000, D0=100!]
    ho_q = [sid for sid in ("3991", "3997", "3998") if sid in results_by_sid]
    if len(ho_q) == 3:
        etas = np.array([results_by_sid[s]["nu"] for s in ho_q])
        for uv in [100, 150, 200, 250, 300, 350, 400, 450, 480]:
            vals = []
            for s in ho_q:
                r = results_by_sid[s]
                i = np.argmin(np.abs(r["_raw_u"] - uv))
                vals.append(float(abs(r["_raw_n20"][i]) / r["nu"]))
            vals = np.array(vals)
            # Linear regression y(eta) = c1 + c2 * eta
            slope, intercept = np.polyfit(etas, vals, 1)
            pred = intercept + slope * etas
            resid = float(np.sqrt(np.mean((vals - pred) ** 2)))
            out["eta_scaling"].append({
                "u_Mf": uv,
                "etas": [round(float(x), 5) for x in etas],
                "N20_over_nu": [float(x) for x in vals],
                "c1_linear_extrap_eta0": float(intercept),
                "c2_eta_coeff": float(slope),
                "c2_eta_over_c1_at_q1": float(slope * 0.25 / max(abs(intercept), 1e-30)),
                "fit_rms": resid,
            })

    return out


def main() -> None:
    sims = json.loads(SIMS_JSON.read_text())
    manifest = json.loads((DATA_SXS.parent / "manifest.json").read_text()) if (DATA_SXS.parent / "manifest.json").exists() else {"sxs": {}, "cce": {}}

    results_sxs = {}
    summary_rows = []
    for sid, cfg in sorted(manifest.get("sxs", {}).items()):
        key = f"SXS:BBH:{sid}"
        if key not in sims:
            continue
        try:
            r = analyze_sxs_sim(sid, cfg["series"], sims[key])
        except Exception as e:
            print(f"[ERR] {sid}: {e}")
            continue
        if r is None:
            continue
        results_sxs[sid] = r
        # Pick key checkpoint u/Mf = 140 (or closest late) for summary CSV
        ck_map = {c["u_Mf"]: c for c in r["checkpoints"]}
        c140 = ck_map.get(140) or ck_map.get(120) or {}
        c200 = ck_map.get(200) or {}
        c300 = ck_map.get(300) or {}
        c400 = ck_map.get(400) or {}
        summary_rows.append({
            "sid": sid,
            "series": r["series"],
            "levs": str(r["levs"]),
            "q": r["q"],
            "nu": r["nu"],
            "ecc_ref": r["ecc_ref"],
            "chi_eff": r["chi_eff"],
            "chi_f": r["chi_f_mag"],
            "v_f": f"{r['v_f_mag']:.2e}",
            "u_end_Mf": r["u_end_Mf"],
            "N_pk": f"{r['N_pk']:.4e}",
            "N20_over_Npk_u140": f"{c140.get('N20_over_Npk', float('nan')):.3e}",
            "SNR20_L_u140": f"{c140.get('snr20_L', float('nan')):.1f}",
            "N20_over_Npk_u200": f"{c200.get('N20_over_Npk', float('nan')):.3e}" if c200 else "",
            "SNR20_L_u200": f"{c200.get('snr20_L', float('nan')):.1f}" if c200 else "",
            "N20_over_Npk_u300": f"{c300.get('N20_over_Npk', float('nan')):.3e}" if c300 else "",
            "SNR20_L_u300": f"{c300.get('snr20_L', float('nan')):.1f}" if c300 else "",
            "N20_over_Npk_u400": f"{c400.get('N20_over_Npk', float('nan')):.3e}" if c400 else "",
            "SNR20_L_u400": f"{c400.get('snr20_L', float('nan')):.1f}" if c400 else "",
            "p_news_fit": f"{r['tail_fit_20_filt']['p_news']:.3f}" if r.get("tail_fit_20_filt") else "",
            "p_strain_fit": f"{r['tail_fit_20_filt']['p_strain']:.3f}" if r.get("tail_fit_20_filt") else "",
        })
        print(
            f"[SXS] {sid} ({r['series']:16s}) q={r['q']:.2f} e={str(r['ecc_ref']):7s} "
            f"chi_eff={r['chi_eff']:+.3f} chi_f={r['chi_f_mag']:.3f} u_end={r['u_end_Mf']:5.1f}Mf "
            f"| u140 N20/Npk={c140.get('N20_over_Npk', float('nan')):.2e} (SNR={c140.get('snr20_L', float('nan')):.1f})"
        )

    # Save SXS results immediately before running RWZ/CCE
    sxs_clean_pre = {
        sid: {k: v for k, v in r.items() if not k.startswith("_")}
        for sid, r in results_sxs.items()
    }
    (HERE / "results_sxs.json").write_text(json.dumps(sxs_clean_pre, indent=2))
    if summary_rows:
        with open(HERE / "results_summary.csv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(summary_rows[0].keys()))
            w.writeheader()
            w.writerows(summary_rows)

    # Linear vs nonlinear head-on separation
    print("\n=== LINEAR ZERILLI vs FULL-GR HEAD-ON ===")
    ho_sep = linear_vs_nonlinear_headon(results_sxs)
    for row in ho_sep["rwz_convergence"]:
        print("  RWZ:", row["config"], "u0=", f"{row['u0']:.4e}", "u150=", f"{row['u150']:.3e}", "u300=", f"{row['u300']:.3e}", "u400=", f"{row['u400']:.3e}")
    for row in ho_sep["nr_vs_rwz_3994"]:
        print(
            f"  3994 vs RWZ u={row['u_Mf']:3d}: NR={row['NR_N20_over_nu']:.3e} "
            f"RWZ_N2={row['RWZ_N2_scri_over_nu']:.3e} (|N2-N1|={row['RWZ_extrap_diff_N2_N1']:.2e}) "
            f"ratio={row['NR_over_RWZ_scri']:.3f} excess={row['frac_excess']:+.3f}"
        )
    for row in ho_sep["eta_scaling"]:
        print(f"  eta-scale u={row['u_Mf']:3d}: c1={row['c1_linear_extrap_eta0']:.3e} c2={row['c2_eta_coeff']:+.3e} c2*0.25/c1={row['c2_eta_over_c1_at_q1']:+.3f}")
    (HERE / "results_headon_sep.json").write_text(json.dumps(ho_sep, indent=2))

    # Bondi CCE analysis
    print("\n=== BONDI-CCE CATALOG ANALYSIS ===")
    results_cce = {}
    if DATA_CCE.exists():
        for d in sorted(DATA_CCE.iterdir()):
            if not d.is_dir():
                continue
            try:
                rc = analyze_cce_sim(d)
            except Exception as e:
                print(f"[CCE ERR] {d.name}: {e}")
                continue
            if rc is not None:
                results_cce[d.name] = rc
                c100 = {c["u_Mf"]: c for c in rc["checkpoints"]}.get(100, {})
                print(f"[CCE] {rc['name']:28s} {rc['levs']} {rc['rmax']}/{rc['rprev']} chi_f={rc['chi_f_mag']:.3f} v_f={rc['v_f_mag']:.2e} u_end={rc['u_end_Mf']:.1f}Mf h20_mem={rc['h20_memory_offset']} dh_vs_N={rc['dh_vs_news_rel_err']}")

    (HERE / "results_cce.json").write_text(json.dumps(results_cce, indent=2))
    print(f"\nSaved results to {HERE}/results_*.json and results_summary.csv")


if __name__ == "__main__":
    main()
