#!/usr/bin/env python3
"""Optional rebuild of the broad SXS diagnostic archive from the pinned catalog.

Use compare_orders.py for the matched-order measurement. This module also
provides the rotation and strain differentiation used by prepare_nr.py.
"""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize_scalar

from qnm_tools import apply_rational_filter, fit_qnms_varpro, kerr_qnm_freq, tail_exponent
from download_data import DATA_DIR
from rpdmb_reader import load_rpdmb, rotate_waveform

HERE = Path(__file__).resolve().parent
DATA_SXS = DATA_DIR / "sxs"
DATA_CCE = DATA_DIR / "cce"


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
    Report the metadata recoil. This rotation does not remove a boost or fix BMS cuts.
    """
    chi_f = np.array(meta.get("remnant_dimensionless_spin", [0.0, 0.0, 0.0]), dtype=np.float64)
    v_f = np.array(meta.get("remnant_velocity", [0.0, 0.0, 0.0]), dtype=np.float64)
    chi_mag = float(np.linalg.norm(chi_f))
    v_mag = float(np.linalg.norm(v_f))

    # For pure head-on (chi_mag < 1e-3), align initial separation axis x1 - x2 to +z
    # to select the axisymmetric quadrupole as in De Amicis et al. (2025).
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
    q_rot[1:] *= -1.0
    data_rot = rotate_waveform(w, q_rot)

    info = {
        "frame_type": frame_note,
        "chi_f_mag": chi_mag,
        "chi_f_vec": chi_f.tolist(),
        "v_f_mag": v_mag,
    }
    return data_rot, info


def compute_news(t: np.ndarray, h_modes: np.ndarray) -> np.ndarray:
    """Differentiate complex radius-scaled strain in catalog time units."""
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
    Reduces 3D nonlinear fit to 1D search over u0 in [-0.7*u_lo, 200].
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


def analyze_sxs_sim(sid: str, cfg: dict):
    series = cfg["series"]
    levs = cfg["levs"]
    lev_hi = levs[-1]
    is_ho = series in ("A_headon", "A_headon_bdry") or sid in ("3873", "3874")
    w_hi = load_rpdmb(DATA_SXS / f"{sid}_Lev{lev_hi}_Strain_N2.h5", through_ell=2)
    meta_use = json.loads((DATA_SXS / f"{sid}_Lev{lev_hi}_metadata.json").read_text())
    Mf = float(meta_use["remnant_mass"])
    m1 = float(meta_use.get("reference_mass1", meta_use.get("initial_mass1", 0.5)))
    m2 = float(meta_use.get("reference_mass2", meta_use.get("initial_mass2", 0.5)))
    nu = (m1 * m2) / ((m1 + m2) ** 2)
    q = max(m1, m2) / min(m1, m2)
    chi1 = meta_use["reference_dimensionless_spin1"]
    chi2 = meta_use["reference_dimensionless_spin2"]
    chi_eff = float((m1 * chi1[2] + m2 * chi2[2]) / (m1 + m2)) if isinstance(chi1, list) and isinstance(chi2, list) else 0.0
    ecc_raw = meta_use.get("reference_eccentricity")
    try:
        ecc = float(str(ecc_raw).replace("<", "").replace(">", ""))
    except (TypeError, ValueError):
        ecc = float("nan")

    data_hi, frame_info = align_remnant_frame(w_hi, meta_use, is_headon=is_ho)
    t_hi = w_hi["t"]
    # News modes for ell=2 (indices 0..4 correspond to m=-2,-1,0,+1,+2)
    news_hi = compute_news(t_hi, data_hi[:, :5])
    # Peak of total quadrupolar Bondi news norm (retarded time origin u = 0 in units of M_f)
    norm_news_hi = np.sqrt(np.sum(np.abs(news_hi) ** 2, axis=1))
    # Seek the merger peak in the same window used by prepare_nr.py.
    t_ch = float(meta_use["common_horizon_time"])
    mask_pk = (t_hi > max(t_hi[0] + 30.0, t_ch - 60.0)) & (t_hi < t_ch + 80.0)
    idx_c = np.where(mask_pk)[0]
    ipk = idx_c[int(np.argmax(norm_news_hi[idx_c]))] if len(idx_c) else int(np.argmax(norm_news_hi))
    t_pk = float(t_hi[ipk])
    N_pk = float(norm_news_hi[ipk])
    N20_pk = float(np.abs(news_hi[ipk, 2]))
    N22_pk = float(np.abs(news_hi[ipk, 4]))
    u_hi = (t_hi - t_pk) / Mf
    u_end = float(u_hi[-1])

    # Each lower resolution uses its own peak and the top-level mass and rotation.
    lev_data = {}
    for lv in levs[:-1]:
        wl = load_rpdmb(DATA_SXS / f"{sid}_Lev{lv}_Strain_N2.h5", through_ell=2)
        dl, _ = align_remnant_frame(wl, meta_use, is_headon=is_ho)
        nl = compute_news(wl["t"], dl[:, :5])
        nrm_l = np.sqrt(np.sum(np.abs(nl) ** 2, axis=1))
        mk_l = (wl["t"] > max(wl["t"][0] + 30.0, t_ch - 60.0)) & (wl["t"] < t_ch + 80.0)
        ic_l = np.where(mk_l)[0]
        ipk_l = ic_l[int(np.argmax(nrm_l[ic_l]))] if len(ic_l) else int(np.argmax(nrm_l))
        u_l = (wl["t"] - wl["t"][ipk_l]) / Mf
        lev_data[lv] = (u_l, nl)

    # The broad archive records differences between orders 2 and 3.
    # The matched and audit tables use all three orders in compare_orders.py.
    ext_news = {}
    psi4_n2 = None
    if cfg["extra"]:
        extra_path = DATA_SXS / f"{sid}_Lev{lev_hi}_ExtraWaveforms.h5"
        we = load_rpdmb(extra_path, group="/Strain_N3.dir", through_ell=2)
        de, _ = align_remnant_frame(we, meta_use, is_headon=is_ho)
        ext_news["Strain_N3"] = ((we["t"]-t_pk)/Mf, compute_news(we["t"], de))
        wp = load_rpdmb(extra_path, group="/Psi4_N2.dir", through_ell=2)
        dp, _ = align_remnant_frame(wp, meta_use, is_headon=is_ho)
        psi4_n2 = ((wp["t"]-t_pk)/Mf, dp)

    # Ratios to differences are descriptive, with no noise probability model.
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
                    row[f"amp_over_dL{mlab}"] = sig / max(dL_amp, 1e-30)
            # N3-N2 extrapolation diff
            if "Strain_N3" in ext_news:
                un3, nn3 = ext_news["Strain_N3"]
                m_w = (u_hi >= uc - 2.5) & (u_hi <= uc + 2.5)
                if np.sum(m_w) >= 3 and un3[-1] >= uc + 2.5:
                    n3i = np.interp(u_hi[m_w], un3, nn3[:, midx].real) + 1j * np.interp(u_hi[m_w], un3, nn3[:, midx].imag)
                    dN = float(np.sqrt(np.mean(np.abs(news_hi[m_w, midx] - n3i) ** 2)))
                    row[f"dN{mlab}"] = dN
                    row[f"amp_over_dN{mlab}"] = sig / max(dN, 1e-30)
        # Curvature data provide a separate diagnostic on the same cuts.
        if psi4_n2 is not None:
            up, dp = psi4_n2
            row["Psi4_20"] = rms_window(up, dp[:, 2], uc, 2.5)
            row["Psi4_22"] = rms_window(up, dp[:, 4], uc, 2.5)
        table_u.append(row)

    # Compare adjacent resolution differences where all three have data.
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

    # Exploratory rational filters. These do not enter the matched result.
    freqs_20 = [w200, -np.conj(w200), w201, -np.conj(w201)]
    if chi_fm > 0.15 and not is_ho:
        freqs_20 += [w220, -np.conj(w220)]
    u_f20, z_f20, sh20 = apply_rational_filter(u_uni, n20_uni, freqs_20, apply_shift=True)

    freqs_22 = [w220, -np.conj(w220), w221, -np.conj(w221)]
    u_f22, z_f22, sh22 = apply_rational_filter(u_uni, n22_uni, freqs_22, apply_shift=True)

    # Linear least-squares QNM fit on [20, 80] Mf when available.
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
            "resid_u140": rms_window(u_uni, res20, 140.0, 3.0) if u_uni[-1] >= 143 else None,
            "resid_u200": rms_window(u_uni, res20, 200.0, 3.0) if u_end > 205 else None,
        }
        qnm_vp22 = {
            "A_qnm_220": float(abs(c22[0])),
            "resid_u100": rms_window(u_uni, res22, 100.0, 3.0),
            "resid_u140": rms_window(u_uni, res22, 140.0, 3.0) if u_uni[-1] >= 143 else None,
            "resid_u200": rms_window(u_uni, res22, 200.0, 3.0) if u_end > 205 else None,
        }

    # Check tail exponent p(u) and power-law fit on (2,0) where resolved!
    tail_fit_20 = None
    tail_fit_20_simple = None
    tail_fit_20_raw = None
    p_u_samples = {}
    if series == "A_headon" and u_end > 300.0:
        # Empirical fits to the late segment on the large-domain head-on runs.
        p_raw, p_sg = tail_exponent(u_uni, np.abs(n20_uni), 20.0, 6.0, 20.0, strain_Convention=True)
        for uc in [150, 200, 250, 300, 350, 400, 450, 480]:
            if uc < u_end - 15.0:
                idx = np.argmin(np.abs(u_uni - uc))
                p_u_samples[str(uc)] = {"p_raw": float(p_raw[idx]), "p_sg": float(p_sg[idx]), "N20_over_nu": float(abs(n20_uni[idx]) / nu)}
        tail_fit_20 = fit_power_law_varpro(u_f20, np.abs(z_f20), 60.0, min(420.0, u_end - 30.0))
        tail_fit_20_raw = fit_power_law_varpro(u_uni, np.abs(n20_uni), 150.0, min(450.0, u_end - 20.0))
        tail_fit_20_simple = fit_simple_power_law(u_uni, np.abs(n20_uni), 150.0, min(450.0, u_end - 20.0))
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
                # A small phase slope alone does not exclude real oscillations.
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
    }


def summary_csv(results: dict) -> str:
    """Blank cells denote missing epochs. No substitution of u=120 for u=140."""
    import io
    stream = io.StringIO()
    rows = []
    for sid, r in sorted(results.items()):
        by_time = {c["u_Mf"]: c for c in r["checkpoints"]}
        row = {k: r[k] for k in ("sid", "series", "levs", "q", "nu", "ecc_ref", "chi_eff",
                                  "chi_f_mag", "v_f_mag", "u_end_Mf", "N_pk")}
        for t in (140, 200, 300, 400):
            ck = by_time.get(t, {})
            for key in ("N20_over_Npk", "amp_over_dL20"):
                row[f"{key}_u{t}"] = ck.get(key, "")
        rows.append(row)
    writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue()


def main() -> None:
    import argparse
    from download_data import verify_files

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--summary-only", action="store_true", help="use the included SXS diagnostic JSON")
    args = parser.parse_args()
    target = HERE / "results_sxs.json"
    if args.summary_only:
        results = json.loads(target.read_text())
    else:
        configs = json.loads((HERE / "sxs_catalog.json").read_text())
        results = {}
        for sid, cfg in configs.items():
            verify_files(sid, cfg, fetch=False)
            print("SXS:BBH:" + sid, cfg["series"], flush=True)
            results[sid] = analyze_sxs_sim(sid, cfg)
        # Avoid replacing a usable table with a partial catalog on a failed download.
        target.write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")
    (HERE / "results_summary.csv").write_text(summary_csv(results))
    print("Saved diagnostics for", len(results), "SXS simulations.")


if __name__ == "__main__":
    main()
