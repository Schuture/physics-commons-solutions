#!/usr/bin/env python3
"""
Stage 3 (PC-003162): Quantitative Observational Validation Against Live NASA
CDAWeb Wind (1 AU) and Parker Solar Probe (20-55 R_sun, Straddling 28 R_sun) Data
=================================================================================
Processes real public NASA CDAWeb observations downloaded to .tmp/PC-003162/data/:
  1. Wind 1 AU (Jan 1-31, 2019):
     - WI_ELM2_3DP (single-instrument ground-computed EESA-Low electron moments:
       DENSITY, AVGTEMP, MAGF, VELOCITY, PTENS, EFLUX, MAGT3, VALID) -> exact
       single-instrument Galilean rest-frame parallel heat flux q_||e / q_0,
       beta_{e||}, Kn_T = lambda_mfp / L_T, T_per/T_par. (Note: inter-instrument
       WI_H5_SWE minus WI_ELM2_3DP velocity differences are explicitly excluded due
       to ~95-207 km/s cross-instrument spacecraft-potential/calibration offsets;
       core drift v_dc is validated on single-instrument Galilean-corrected PSP PAD.)
  2. Parker Solar Probe near-Sun (Encounters 4, 6, 7: Jan-Feb 2020, Sep-Oct 2020,
     Jan 2021; spanning r = 20.4 - 54.6 R_sun, explicitly straddling Cattell+2022's
     ~28 R_sun whistler onset!):
     - PSP_FLD_L3_SQTN_RFS_V1V2 (n_e, T_ec) + PSP_FLD_L2_MAG_RTN_1MIN (B_RTN) +
       PSP_SWP_SPI_SF00_L3_MOM (SUN_DIST, V_RTN) -> radial profiles of n_e(r), T_ec(r),
       B(r), beta_{e||}(r), Kn_T(r), and fraction of time above whistler threshold!
     - PSP_SWP_SPE_SF0_L3_PAD (7 x 3-hr radial snapshots at 20, 24, 28, 29, 36, 48, 54 Rs):
       direct strahl FWHM (at E ~ 253-314 eV), sunward ambipolar deficit ratio
       f(180 deg)/f(90 deg) (at E ~ 164-253 eV), and zero-current-frame parallel
       heat flux q_||e / q_0 binned by (r/R_sun, beta_{e||}, Kn_T)!

Outputs compact JSON + CSV summaries to submission/PC-003162/.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("NUMBA_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import re
import csv
import json
import time
import datetime
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

# Exact physical constants (CGS)
AU_CM = 1.495978707e13
RSUN_KM = 6.957e5
RSUN_CM = 6.957e10
EV_TO_K = 11604.51812
VTH_1EV_CMS = 5.9309696e7    # sqrt(2 * 1 eV / m_e) in cm/s
HALF_ME_KMS2_EV = 2.842815e-6  # 0.5 * m_e * (1 km/s)^2 in eV
BETA_PREF = 0.402672         # n[cm^-3] * T[eV] * 1.60218e-12 / ((B[nT]*1e-5)^2 / (8 pi))
TAU_E_PREF = 3.4414e5        # Braginskii tau_e [s] = 3.4414e5 * T[eV]^{3/2} / (n[cm^-3] * lnLambda)


def parse_epoch_unix(d_str, t_str):
    """Parse CDAWeb dd-mm-yyyy hh:mm:ss.ms[.us.ns] into UTC unix timestamp (float seconds)."""
    dd, mm, yyyy = int(d_str[0:2]), int(d_str[3:5]), int(d_str[6:10])
    hh, mi = int(t_str[0:2]), int(t_str[3:5])
    sec_parts = t_str[6:].split(".")
    ss = int(sec_parts[0])
    frac = 0.0
    if len(sec_parts) >= 2 and sec_parts[1]:
        frac = int(sec_parts[1]) / (10.0 ** len(sec_parts[1]))
    dt = datetime.datetime(yyyy, mm, dd, hh, mi, ss, tzinfo=datetime.timezone.utc)
    return dt.timestamp() + frac


def compute_coulomb_knudsen(n_cm3, T_eV, r_cm, gamma_T=2.0 / 3.0):
    """Exact Braginskii electron mean free path lambda_mfp and Kn_T = lambda_mfp / (r / gamma_T)."""
    lnLam = 24.0 - np.log(np.sqrt(np.maximum(n_cm3, 1e-6)) / np.maximum(T_eV, 0.1))
    tau_e = TAU_E_PREF * (np.maximum(T_eV, 0.1) ** 1.5) / (np.maximum(n_cm3, 1e-6) * lnLam)
    v_th = VTH_1EV_CMS * np.sqrt(np.maximum(T_eV, 0.1))
    lam_mfp = v_th * tau_e
    L_T = r_cm / gamma_T
    return lam_mfp / L_T, lam_mfp / r_cm, lnLam


def load_wind_3dp(path):
    """Parse WI_ELM2_3DP ASCII file and compute exact rest-frame parallel heat flux q_||e / q_0."""
    rows = []
    with open(path, "r", errors="ignore") as fh:
        for ln in fh:
            if not ln or ln[0] == "#" or ln[0].isalpha():
                continue
            p = ln.split()
            if len(p) < 23:
                continue
            try:
                valid = int(float(p[4]))
                if valid != 1:
                    continue
                t = parse_epoch_unix(p[0], p[1])
                vals = [float(x) for x in p[2:23]]
                # vals: 0=n, 1=Tavg, 2=valid, 3-5=B(x,y,z), 6-8=V(x,y,z), 9-14=P(xx,yy,zz,xy,xz,yz),
                #       15-17=Eflux(x,y,z), 18-20=T_per1, T_per2, T_para (21=unused? len=22: 0..21!)
                if any(abs(v) > 1e20 or not np.isfinite(v) for v in vals):
                    continue
                if vals[0] <= 0.1 or vals[0] > 200.0 or vals[1] <= 1.0 or vals[1] > 100.0:
                    continue
                rows.append((t, *vals))
            except Exception:
                continue
    arr = np.array(rows, dtype=np.float64)
    t = arr[:, 0]
    n = arr[:, 1]
    Tavg = arr[:, 2]
    B = arr[:, 4:7]
    V_kms = arr[:, 7:10]
    Pxx, Pyy, Pzz, Pxy, Pxz, Pyz = [arr[:, k] for k in range(10, 16)]
    Ef = arr[:, 16:19]
    T_per = 0.5 * (arr[:, 19] + arr[:, 20])
    T_par = arr[:, 21]

    Bmag = np.linalg.norm(B, axis=1)
    good = (Bmag > 0.3) & (Bmag < 80.0) & (T_par > 1.0) & (T_per > 1.0) & (T_par < 100.0) & (T_per < 100.0)
    t, n, Tavg, B, Bmag, V_kms, Pxx, Pyy, Pzz, Pxy, Pxz, Pyz, Ef, T_per, T_par = [
        x[good] for x in (t, n, Tavg, B, Bmag, V_kms, Pxx, Pyy, Pzz, Pxy, Pxz, Pyz, Ef, T_per, T_par)
    ]

    # Exact Galilean transformation of energy flux to electron rest frame:
    # q_e = E_flux - V . P - (0.5 * Tr(P) + 0.5 * m_e * n * V^2) * V
    V_cms = V_kms * 1e5
    V2_kms = np.sum(V_kms * V_kms, axis=1)
    half_trP = 0.5 * (Pxx + Pyy + Pzz)
    ke_dens = HALF_ME_KMS2_EV * n * V2_kms  # eV / cm^3
    VPx = V_cms[:, 0] * Pxx + V_cms[:, 1] * Pxy + V_cms[:, 2] * Pxz
    VPy = V_cms[:, 0] * Pxy + V_cms[:, 1] * Pyy + V_cms[:, 2] * Pyz
    VPz = V_cms[:, 0] * Pxz + V_cms[:, 1] * Pyz + V_cms[:, 2] * Pzz
    qx = Ef[:, 0] - VPx - (half_trP + ke_dens) * V_cms[:, 0]
    qy = Ef[:, 1] - VPy - (half_trP + ke_dens) * V_cms[:, 1]
    qz = Ef[:, 2] - VPz - (half_trP + ke_dens) * V_cms[:, 2]

    bhat = B / Bmag[:, None]
    q_par_signed = qx * bhat[:, 0] + qy * bhat[:, 1] + qz * bhat[:, 2]
    # Anti-sunward direction in GSE has -Bx (since +X_GSE points toward Sun)
    # Use |q_par| (magnitude along B) and record fraction outward along Parker spiral
    v_th = VTH_1EV_CMS * np.sqrt(Tavg)
    q0 = 1.5 * n * Tavg * v_th
    q_over_q0 = np.abs(q_par_signed) / q0

    # Keep physical solar-wind heat flux values (exclude spacecraft-potential/eclipse glitches)
    ok = (q_over_q0 > 1e-4) & (q_over_q0 < 1.5)
    t, n, Tavg, T_par, T_per, Bmag, bhat, V_kms, q_over_q0, q_par_signed = [
        x[ok] for x in (t, n, Tavg, T_par, T_per, Bmag, bhat, V_kms, q_over_q0, q_par_signed)
    ]

    beta_epar = BETA_PREF * n * T_par / (Bmag * Bmag)
    Kn_T, Kn_r, _ = compute_coulomb_knudsen(n, Tavg, AU_CM, gamma_T=2.0 / 3.0)
    return {
        "t": t, "n": n, "Tavg": Tavg, "T_par": T_par, "T_per": T_per,
        "Bmag": Bmag, "bhat": bhat, "V_kms": V_kms, "q_over_q0": q_over_q0, "q_par_signed": q_par_signed,
        "beta_epar": beta_epar, "Kn_T": Kn_T, "Kn_r": Kn_r,
    }


def load_wind_swe(paths):
    """Parse WI_H5_SWE ASCII files -> timestamps, core & total velocities & temperatures."""
    rows = []
    for path in paths:
        with open(path, "r", errors="ignore") as fh:
            for ln in fh:
                if not ln or ln[0] == "#" or ln[0].isalpha() or ln.lstrip().startswith("("):
                    continue
                p = ln.split()
                if len(p) < 14:
                    continue
                try:
                    t = parse_epoch_unix(p[0], p[1])
                    vals = [float(x) for x in p[2:14]]
                    # 0=Ne, 1=Nc, 2=Tepal, 3=Teper, 4=Tcpal, 5=Tcper, 6-8=Ue, 9-11=Uec
                    if any(abs(v) > 1e20 or not np.isfinite(v) for v in vals):
                        continue
                    if vals[0] <= 0.1 or vals[4] <= 1e4 or vals[4] > 2e6:
                        continue
                    rows.append((t, *vals))
                except Exception:
                    continue
    arr = np.array(rows, dtype=np.float64)
    order = np.argsort(arr[:, 0])
    arr = arr[order]
    return {
        "t": arr[:, 0], "Ne": arr[:, 1], "Nc": arr[:, 2],
        "Te_pal_eV": arr[:, 3] / EV_TO_K, "Te_per_eV": arr[:, 4] / EV_TO_K,
        "Tc_pal_eV": arr[:, 5] / EV_TO_K, "Tc_per_eV": arr[:, 6] / EV_TO_K,
        "Ue": arr[:, 7:10], "Uec": arr[:, 10:13],
    }


def match_nearest(t_ref, t_src, max_dt=60.0):
    """Return index into sorted t_src nearest to each t_ref, and boolean mask |dt| <= max_dt."""
    idx = np.searchsorted(t_src, t_ref)
    idx = np.clip(idx, 1, len(t_src) - 1)
    left = t_src[idx - 1]
    right = t_src[idx]
    choose_left = np.abs(t_ref - left) <= np.abs(right - t_ref)
    best = np.where(choose_left, idx - 1, idx)
    ok = np.abs(t_ref - t_src[best]) <= max_dt
    return best, ok


def load_psp_table(path, n_cols):
    """Generic fast parser for PSP CDAWeb ASCII files (SQTN, MAG_1MIN, SPI_MOM)."""
    rows = []
    with open(path, "r", errors="ignore") as fh:
        for ln in fh:
            if not ln or ln[0] == "#" or ln[0].isalpha() or ln.lstrip().startswith("("):
                continue
            p = ln.split()
            if len(p) < 2 + n_cols:
                continue
            try:
                t = parse_epoch_unix(p[0], p[1])
                vals = [float(x) for x in p[2:2 + n_cols]]
                if any(abs(v) > 1e20 or not np.isfinite(v) for v in vals):
                    continue
                rows.append((t, *vals))
            except Exception:
                continue
    if not rows:
        return np.zeros((0, 1 + n_cols))
    arr = np.array(rows, dtype=np.float64)
    return arr[np.argsort(arr[:, 0])]


def parse_psp_pad_file(path):
    """
    Parse PSP_SWP_SPE_SF0_L3_PAD ASCII file.
    Extracts pitch-angle grid (12 bins), energy grid (32 bins), timestamps, quality flag,
    and 3D array eflux[N_scans, 32, 12] in eV / (cm^2 s sr eV).
    """
    pa_vals = None
    e_vals = None
    times = []
    qflags = []
    eflux_list = []

    with open(path, "r", errors="ignore") as fh:
        for ln in fh:
            if ln.startswith("# depend_1 is PITCHANGLE:"):
                nums = re.findall(r"[-+]?\d*\.\d+(?:[eE][-+]?\d+)?", ln)
                pa_vals = np.array([float(x) for x in nums[:12]], dtype=np.float64)
                continue
            if ln.startswith("# depend_2 is ENERGY_VALS:"):
                nums = re.findall(r"[-+]?\d*\.\d+(?:[eE][-+]?\d+)?", ln)
                # Extract unique decreasing energies (32 channels)
                seen = []
                for x in nums:
                    v = float(x)
                    if not seen or abs(v - seen[-1]) > 1e-3:
                        if v not in seen:
                            seen.append(v)
                    if len(seen) == 32:
                        break
                e_vals = np.array(seen, dtype=np.float64)
                continue
            if not ln or ln[0] == "#" or ln[0].isalpha() or ln.lstrip().startswith("("):
                continue
            p = ln.split()
            # Columns: date(0), time(1), qf1(2), qf2(3), Bx(4), By(5), Bz(6), then 384 = 32*12 eflux values!
            if len(p) < 7 + 384:
                continue
            try:
                qf = int(float(p[2]))
                # Skip only Counter Overflow (bit 0) or Spoiler Test (bit 3); keep Attenuator Engaged (bit 4)
                # since L3 PAD is calibrated for the near-Sun attenuator!
                if (qf & 0b01001) != 0:
                    continue
                t = parse_epoch_unix(p[0], p[1])
                ef = np.array([float(x) for x in p[7:7 + 384]], dtype=np.float64)
                ef = np.where((ef > 0.0) & (ef < 1e20) & np.isfinite(ef), ef, np.nan)
                # Verify ordering from header: depend_1=PA (12, fastest), depend_2=E (32, slowest) -> shape (32, 12)
                ef2d = ef.reshape((32, 12))
                times.append(t)
                qflags.append(qf)
                eflux_list.append(ef2d)
            except Exception:
                continue
    return {
        "t": np.array(times, dtype=np.float64),
        "pa_deg": pa_vals,
        "E_eV": e_vals,
        "eflux": np.array(eflux_list, dtype=np.float64),
    }


def extract_psp_pad_observables(pad_dict, t_bg, r_Rs_bg, n_bg, Tc_bg, Bmag_bg, bhat_rtn_bg, V_rtn_bg):
    """
    Match PSP SPAN-E PAD scans to QTN/MAG/SPI background (<= 90 s) and compute:
      - Strahl FWHM at E ~ 253 eV (exact Halekas+2021 / Bercic+2019 channel!)
      - Sunward ambipolar deficit ratio f(172.5 deg) / f(90 deg) at E ~ 204 eV
      - Exact SOLAR-WIND-FRAME Galilean-transformed suprathermal + zero-current
        core-balanced parallel electron heat flux q_||e / q_0 and core drift v_dc / v_{th,c}
        using signed U_|| = V_RTN . bhat_out from SPI_MOM + MAG_1MIN!
    """
    t_pad = pad_dict["t"]
    if len(t_pad) == 0:
        return []
    pa = pad_dict["pa_deg"]
    E = pad_dict["E_eV"]
    ef_all = pad_dict["eflux"]  # (N, 32, 12)
    sin_pa = np.sin(np.deg2rad(pa))
    dtheta = np.deg2rad(15.0)
    # Sort energies ascending for clean numerical integration
    e_ord = np.argsort(E)
    E_asc = E[e_ord]
    dE = np.gradient(E_asc)
    v_E_cms = VTH_1EV_CMS * np.sqrt(E_asc)  # exact electron speed v(E) = sqrt(2 E / m_e) [cm/s]

    # Energy channel indices for FWHM (~253 eV) and sunward deficit (~204 eV)
    i_fwhm = int(np.argmin(np.abs(E_asc - 280.0)))
    i_def = int(np.argmin(np.abs(E_asc - 200.0)))

    idx, ok = match_nearest(t_pad, t_bg, max_dt=90.0)
    out_rows = []
    stride = max(1, len(t_pad) // 400)
    for k in range(0, len(t_pad), stride):
        if not ok[k]:
            continue
        ib = idx[k]
        r_Rs = float(r_Rs_bg[ib])
        n_e = float(n_bg[ib])
        T_c = float(Tc_bg[ib])
        B_nT = float(Bmag_bg[ib])
        if n_e <= 1.0 or T_c <= 2.0 or B_nT <= 1.0:
            continue

        ef = ef_all[k, e_ord, :]  # (32, 12) in eV / (cm^2 s sr eV)
        pad_s = ef[i_fwhm, :]
        if np.sum(np.isfinite(pad_s)) < 8:
            continue
        valid_j = np.isfinite(pad_s)
        pad_s_clean = np.interp(pa, pa[valid_j], pad_s[valid_j])
        # Determine outward strahl polarity (peak near 0 deg -> +bhat, or 180 deg -> -bhat)
        if pad_s_clean[0] + pad_s_clean[1] >= pad_s_clean[-1] + pad_s_clean[-2]:
            pa_out = pa
            ef_out = ef
            b_sign = 1.0
        else:
            pa_out = 180.0 - pa[::-1]
            ef_out = ef[:, ::-1]
            b_sign = -1.0

        # 1. Strahl FWHM at ~253 eV (relative to 90 deg halo baseline)
        ps = ef_out[i_fwhm, :]
        vj = np.isfinite(ps)
        ps_c = np.interp(pa_out, pa_out[vj], ps[vj])
        p_pk = float(max(ps_c[0], ps_c[1]))
        p_90 = float(0.5 * (ps_c[5] + ps_c[6]))
        if p_pk > 1.15 * p_90 and p_90 > 0:
            half_v = 0.5 * (p_pk + p_90)
            fwhm_deg = 180.0
            for j in range(1, 7):
                if ps_c[j] <= half_v:
                    frac = (half_v - ps_c[j]) / max(ps_c[j - 1] - ps_c[j], 1e-30)
                    a_half = pa_out[j] - frac * (pa_out[j] - pa_out[j - 1])
                    fwhm_deg = 2.0 * float(a_half)
                    break
        else:
            fwhm_deg = 180.0

        # 2. Sunward deficit ratio f(172.5 deg) / f(90 deg) at ~204 eV
        pd_ch = ef_out[i_def, :]
        if np.isfinite(pd_ch[-1]) and np.isfinite(pd_ch[5]) and np.isfinite(pd_ch[6]):
            p90_d = 0.5 * (pd_ch[5] + pd_ch[6])
            deficit = float(pd_ch[-1] / max(p90_d, 1e-30))
        else:
            deficit = np.nan

        # 3. Exact Solar-Wind-Frame Galilean-shifted suprathermal + zero-current core-balanced
        #    electron heat flux q_||e / q_0 and sunward core drift v_dc / v_{th,c}:
        #      w = v - U_|| bhat_out,  U_|| = V_RTN . (b_sign * bhat_RTN)
        #      Gamma_sw = Gamma_sc - n_s * U_||
        #      Q_sw     = Q_sc - U_|| * (3/2 P_{||,s} + P_{perp,s}) + 3 * KE_U * Gamma_sc - KE_U * U_|| * n_s
        #      q_||     = Q_sw - (5/2) T_c * Gamma_sw,   v_dc = -Gamma_sw / n_e
        U_par_kms = float(np.dot(V_rtn_bg[ib], b_sign * bhat_rtn_bg[ib]))
        U_par_cms = U_par_kms * 1.0e5
        KE_U_eV = HALF_ME_KMS2_EV * (U_par_kms * U_par_kms)

        e_min_cut = max(35.0, 1.8 * T_c)
        sel_E = (E_asc >= e_min_cut) & (E_asc <= 1500.0)
        ef_sub = np.nan_to_num(ef_out[sel_E, :], nan=0.0)
        dOmega = 2.0 * np.pi * sin_pa * dtheta  # (12,)
        mu_out = np.cos(np.deg2rad(pa_out))
        E_s = E_asc[sel_E, None]
        dE_s = dE[sel_E, None]
        v_s = v_E_cms[sel_E, None]
        w_vol = dOmega[None, :] * dE_s

        n_s = float(np.sum((ef_sub / (E_s * v_s)) * w_vol))
        Gam_sc = float(np.sum((ef_sub / E_s) * mu_out[None, :] * w_vol))
        Q_sc = float(np.sum(ef_sub * mu_out[None, :] * w_vol))
        P_par_s = float(np.sum((ef_sub / (E_s * v_s)) * (2.0 * E_s * (mu_out[None, :] ** 2)) * w_vol))
        P_per_s = float(np.sum((ef_sub / (E_s * v_s)) * (E_s * (1.0 - mu_out[None, :] ** 2)) * w_vol))

        Gam_sw = Gam_sc - n_s * U_par_cms
        Q_sw = Q_sc - U_par_cms * (1.5 * P_par_s + P_per_s) + 3.0 * KE_U_eV * Gam_sc - KE_U_eV * U_par_cms * n_s
        q_par = Q_sw - 2.5 * T_c * Gam_sw
        v_th_c = VTH_1EV_CMS * np.sqrt(T_c)
        q0 = 1.5 * n_e * T_c * v_th_c
        q_over_q0 = q_par / q0
        v_dc_over_vth = -(Gam_sw / n_e) / v_th_c

        if not (0.002 < q_over_q0 < 1.2):
            continue
        beta_epar = BETA_PREF * n_e * T_c / (B_nT * B_nT)
        Kn_T, Kn_r, _ = compute_coulomb_knudsen(n_e, T_c, r_Rs * RSUN_CM, gamma_T=2.0 / 3.0)
        out_rows.append({
            "r_Rs": r_Rs, "n_e": n_e, "T_c": T_c, "B_nT": B_nT, "U_par_kms": U_par_kms,
            "ns_over_ne": n_s / n_e, "beta_epar": beta_epar, "Kn_T": Kn_T, "Kn_r": Kn_r,
            "q_over_q0": q_over_q0, "v_dc_over_vth": v_dc_over_vth,
            "fwhm_deg": fwhm_deg, "sunward_deficit": deficit,
        })
    return out_rows


def binned_stats(vals, n_boot=300, seed=42):
    v = np.asarray(vals, dtype=np.float64)
    v = v[np.isfinite(v)]
    if len(v) < 5:
        return None
    med = float(np.median(v))
    q25 = float(np.percentile(v, 25))
    q75 = float(np.percentile(v, 75))
    rng = np.random.default_rng(seed)
    boots = [np.median(rng.choice(v, size=len(v), replace=True)) for _ in range(n_boot)]
    ci_lo, ci_hi = float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))
    return {"n": int(len(v)), "median": med, "q25": q25, "q75": q75, "ci95_lo": ci_lo, "ci95_hi": ci_hi}


def run_stage3_observations():
    t0 = time.time()
    print("=" * 78)
    print("STAGE 3 (PC-003162): LIVE NASA CDAWEB WIND (1 AU) + PSP (20-70 R_sun) ANALYSIS")
    print("=" * 78)
    raw_wind = ".tmp/PC-003162/data/wind_3dp_full_201901.txt"
    out_json = os.path.join(SCRIPT_DIR, "stage3_wind_psp_observations.json")
    if not os.path.exists(raw_wind):
        if os.path.exists(out_json):
            print(f"  Raw CDAWeb cache ({raw_wind}) not present; reusing bundled observational summary: {out_json}")
            return
        raise FileNotFoundError(f"Neither raw CDAWeb file ({raw_wind}) nor cached summary ({out_json}) found.")
    out = {}

    # ------------------------------------------------------------------
    # 1. Wind 1 AU (Jan 2019): Single-instrument WI_ELM2_3DP Galilean moments
    # ------------------------------------------------------------------
    print("\n[Obs 1] Loading Wind 1 AU (single-instrument WI_ELM2_3DP, Jan 1-31, 2019)...")
    w3 = load_wind_3dp(".tmp/PC-003162/data/wind_3dp_full_201901.txt")
    # Internal single-instrument consistency check: outward Parker-spiral heat-flux fraction
    # (anti-sunward in GSE has -bhat_x; outward q_par has sgn(q_par * (-bhat_x)) > 0)
    outward_frac = float(np.mean((w3["q_par_signed"] * (-w3["bhat"][:, 0])) > 0))
    print(f"  Wind 3DP valid samples: N = {len(w3['t'])} (anti-sunward outward q_|| fraction = {outward_frac*100:.1f}%)")
    print(f"  Wind 1 AU overall medians: Kn_T={np.median(w3['Kn_T']):.2f} (IQR {np.percentile(w3['Kn_T'],25):.2f}-{np.percentile(w3['Kn_T'],75):.2f}), "
          f"beta_e||={np.median(w3['beta_epar']):.2f} ({np.percentile(w3['beta_epar'],25):.2f}-{np.percentile(w3['beta_epar'],75):.2f}), "
          f"q/q0={np.median(w3['q_over_q0']):.4f}")

    # Bin Wind 1 AU by Kn_T (Bale+2013 collisional-to-collisionless transition!)
    kn_edges = [0.03, 0.1, 0.2, 0.35, 0.6, 1.0, 2.0, 4.0, 10.0]
    wind_by_kn = []
    print("\n  Wind 1 AU binned by Kn_T = lambda_mfp / L_T (gamma_T = 2/3):")
    for i in range(len(kn_edges) - 1):
        m = (w3["Kn_T"] >= kn_edges[i]) & (w3["Kn_T"] < kn_edges[i + 1])
        st_q = binned_stats(w3["q_over_q0"][m])
        if st_q is None:
            continue
        st_b = binned_stats(w3["beta_epar"][m])
        kn_med = float(np.median(w3["Kn_T"][m]))
        row = {
            "kn_lo": kn_edges[i], "kn_hi": kn_edges[i + 1], "Kn_T_med": kn_med,
            "n": st_q["n"], "beta_med": st_b["median"],
            "q_q0_med": st_q["median"], "q_q0_q25": st_q["q25"], "q_q0_q75": st_q["q75"],
            "q_q0_ci95_lo": st_q["ci95_lo"], "q_q0_ci95_hi": st_q["ci95_hi"],
        }
        wind_by_kn.append(row)
        print(f"    Kn_T=[{kn_edges[i]:4.2f},{kn_edges[i+1]:4.2f}] (med={kn_med:4.2f}, N={st_q['n']:4d}, beta={st_b['median']:4.2f}): "
              f"q/q0={st_q['median']:.4f} [{st_q['q25']:.4f}-{st_q['q75']:.4f}]")

    # Bin Wind 1 AU by beta_e|| in the collisionless regime (Kn_T > 0.5) to test the 1/beta_e|| whistler ceiling!
    beta_edges = [0.1, 0.25, 0.5, 0.8, 1.2, 2.0, 3.5, 6.0, 15.0]
    wind_by_beta = []
    print("\n  Wind 1 AU (Kn_T > 0.5) binned by beta_e|| (testing whistler heat-flux regulation):")
    for i in range(len(beta_edges) - 1):
        m = (w3["Kn_T"] >= 0.5) & (w3["beta_epar"] >= beta_edges[i]) & (w3["beta_epar"] < beta_edges[i + 1])
        st_q = binned_stats(w3["q_over_q0"][m])
        if st_q is None:
            continue
        b_med = float(np.median(w3["beta_epar"][m]))
        kn_med = float(np.median(w3["Kn_T"][m]))
        q90 = float(np.percentile(w3["q_over_q0"][m], 90))
        row = {
            "beta_lo": beta_edges[i], "beta_hi": beta_edges[i + 1], "beta_med": b_med, "Kn_T_med": kn_med,
            "n": st_q["n"], "q_q0_med": st_q["median"], "q_q0_q25": st_q["q25"], "q_q0_q75": st_q["q75"],
            "q_q0_p90": q90,
        }
        wind_by_beta.append(row)
        print(f"    beta=[{beta_edges[i]:4.2f},{beta_edges[i+1]:5.2f}] (med={b_med:4.2f}, N={st_q['n']:4d}, Kn={kn_med:4.2f}): "
              f"q/q0 med={st_q['median']:.4f}, p90={q90:.4f}")

    # Joint 2D (Kn_T, beta_e||) binning on Wind 1 AU!
    kn_2d = [0.05, 0.3, 1.0, 10.0]
    beta_2d = [0.1, 0.5, 1.5, 10.0]
    wind_2d = []
    for ik in range(len(kn_2d) - 1):
        for ib in range(len(beta_2d) - 1):
            m = ((w3["Kn_T"] >= kn_2d[ik]) & (w3["Kn_T"] < kn_2d[ik + 1])
                 & (w3["beta_epar"] >= beta_2d[ib]) & (w3["beta_epar"] < beta_2d[ib + 1]))
            st_q = binned_stats(w3["q_over_q0"][m])
            if st_q is None:
                continue
            wind_2d.append({
                "kn_bin": f"[{kn_2d[ik]},{kn_2d[ik+1]}]", "beta_bin": f"[{beta_2d[ib]},{beta_2d[ib+1]}]",
                "Kn_med": float(np.median(w3["Kn_T"][m])), "beta_med": float(np.median(w3["beta_epar"][m])),
                "n": st_q["n"], "q_q0_med": st_q["median"], "q_q0_iqr": [st_q["q25"], st_q["q75"]],
            })

    out["wind_1au"] = {
        "n_valid_3dp": int(len(w3["t"])), "outward_q_frac": outward_frac,
        "by_kn": wind_by_kn, "by_beta_high_kn": wind_by_beta, "joint_2d": wind_2d,
    }

    # ------------------------------------------------------------------
    # 2. PSP Encounters 4, 6, 7 (20.4 - 70 R_sun): Radial plasma profile + PAD observables
    # ------------------------------------------------------------------
    print("\n[Obs 2] Loading PSP Encounters 4, 6, 7 (SQTN + MAG_1MIN + SPI_MOM, 20-70 R_sun)...")
    psp_bg_all = []
    bg_by_enc = {}
    for enc in ["E4", "E6", "E7"]:
        sq = load_psp_table(f".tmp/PC-003162/data/psp_{enc}_sqtn.txt", 2)  # t, ne, Tec
        mg = load_psp_table(f".tmp/PC-003162/data/psp_{enc}_mag.txt", 3)   # t, Br, Bt, Bn
        sp = load_psp_table(f".tmp/PC-003162/data/psp_{enc}_spi.txt", 5)   # t, sun_dist_km, dens, Vx, Vy, Vz
        if len(sq) == 0 or len(mg) == 0 or len(sp) == 0:
            continue
        # Match MAG 1-min timestamps to SQTN & SPI (<= 90 s)
        t_m = mg[:, 0]
        Bvec = mg[:, 1:4]
        Bmag = np.linalg.norm(Bvec, axis=1)
        i_sq, ok_sq = match_nearest(t_m, sq[:, 0], max_dt=90.0)
        i_sp, ok_sp = match_nearest(t_m, sp[:, 0], max_dt=90.0)
        ok = ok_sq & ok_sp & (Bmag > 1.0) & (Bmag < 2000.0) & (sq[i_sq, 1] > 5.0) & (sq[i_sq, 2] > 2.0) & (sq[i_sq, 2] < 150.0)
        t_ok = t_m[ok]
        r_Rs = sp[i_sp[ok], 1] / RSUN_KM
        ne = sq[i_sq[ok], 1]
        Tc = sq[i_sq[ok], 2]
        Bm = Bmag[ok]
        bhat_rtn = Bvec[ok] / Bm[:, None]
        V_rtn = sp[i_sp[ok], 3:6]
        Usw = np.abs(V_rtn[:, 0])
        beta_e = BETA_PREF * ne * Tc / (Bm * Bm)
        Kn_T, Kn_r, _ = compute_coulomb_knudsen(ne, Tc, r_Rs * RSUN_CM, gamma_T=2.0 / 3.0)
        bg_by_enc[enc] = (t_ok, r_Rs, ne, Tc, Bm, bhat_rtn, V_rtn)
        for j in range(len(t_ok)):
            psp_bg_all.append((r_Rs[j], ne[j], Tc[j], Bm[j], Usw[j], beta_e[j], Kn_T[j]))
        print(f"  PSP {enc}: N={len(t_ok)} 1-min samples, r=[{np.min(r_Rs):.1f}, {np.max(r_Rs):.1f}] R_sun")

    bg_arr = np.array(psp_bg_all, dtype=np.float64)
    r_edges = [20.0, 24.0, 28.0, 34.0, 42.0, 52.0, 68.0]
    psp_radial = []
    print("\n  PSP Combined E4+E6+E7 Radial Profile (straddling 28 R_sun!):")
    for i in range(len(r_edges) - 1):
        m = (bg_arr[:, 0] >= r_edges[i]) & (bg_arr[:, 0] < r_edges[i + 1])
        if np.sum(m) < 20:
            continue
        r_m = float(np.median(bg_arr[m, 0]))
        ne_m = float(np.median(bg_arr[m, 1]))
        Tc_m = float(np.median(bg_arr[m, 2]))
        B_m = float(np.median(bg_arr[m, 3]))
        U_m = float(np.median(bg_arr[m, 4]))
        b_st = binned_stats(bg_arr[m, 5])
        kn_st = binned_stats(bg_arr[m, 6])
        frac_b03 = float(np.mean(bg_arr[m, 5] >= 0.30))
        frac_b05 = float(np.mean(bg_arr[m, 5] >= 0.50))
        frac_b10 = float(np.mean(bg_arr[m, 5] >= 1.00))
        row = {
            "r_lo": r_edges[i], "r_hi": r_edges[i + 1], "r_med": r_m, "n": int(np.sum(m)),
            "ne_med": ne_m, "Tc_med": Tc_m, "B_med": B_m, "Usw_med": U_m,
            "beta_med": b_st["median"], "beta_q25": b_st["q25"], "beta_q75": b_st["q75"],
            "Kn_T_med": kn_st["median"], "Kn_T_q25": kn_st["q25"], "Kn_T_q75": kn_st["q75"],
            "frac_beta_ge_0p3": frac_b03, "frac_beta_ge_0p5": frac_b05, "frac_beta_ge_1p0": frac_b10,
        }
        psp_radial.append(row)
        print(f"    r=[{r_edges[i]:4.1f},{r_edges[i+1]:4.1f}] Rs (med={r_m:4.1f}, N={row['n']:4d}): "
              f"n={ne_m:5.0f}, Tc={Tc_m:4.1f} eV, B={B_m:5.1f} nT | beta={b_st['median']:.3f} [{b_st['q25']:.3f}-{b_st['q75']:.3f}], "
              f"Kn_T={kn_st['median']:.2f} | P(beta>=0.3)={frac_b03*100:4.1f}%, P(beta>=0.5)={frac_b05*100:4.1f}%")

    # 3. Parse all 7 PSP SPAN-E L3 PAD radial snapshots (20 -> 54 R_sun)
    print("\n[Obs 3] Extracting PSP SPAN-E L3 PAD Observables (q/q0, Strahl FWHM, Sunward Deficit, v_dc) across 20-54 R_sun:")
    pad_files = [
        ("E6_20Rs", "E6"), ("E6_24Rs", "E6"), ("E4_28Rs", "E4"),
        ("E6_29Rs", "E6"), ("E6_36Rs", "E6"), ("E6_48Rs", "E6"), ("E4_54Rs", "E4"),
    ]
    psp_pad_summary = []
    all_pad_rows = []
    for tag, enc in pad_files:
        fp = f".tmp/PC-003162/data/psp_pad_{tag}.txt"
        if not os.path.exists(fp) or enc not in bg_by_enc:
            continue
        pdict = parse_psp_pad_file(fp)
        t_ok, r_Rs, ne, Tc, Bm, bhat_rtn, V_rtn = bg_by_enc[enc]
        rows = extract_psp_pad_observables(pdict, t_ok, r_Rs, ne, Tc, Bm, bhat_rtn, V_rtn)
        all_pad_rows.extend(rows)
        if len(rows) < 5:
            continue
        r_vals = [x["r_Rs"] for x in rows]
        r_med = float(np.median(r_vals))
        b_st = binned_stats([x["beta_epar"] for x in rows])
        kn_st = binned_stats([x["Kn_T"] for x in rows])
        q_st = binned_stats([x["q_over_q0"] for x in rows])
        fw_st = binned_stats([x["fwhm_deg"] for x in rows])
        df_st = binned_stats([x["sunward_deficit"] for x in rows])
        vd_st = binned_stats([x["v_dc_over_vth"] for x in rows])
        u_med = float(np.median([x["U_par_kms"] for x in rows]))
        srow = {
            "window": tag, "r_Rs_med": r_med, "r_Rs_min": float(min(r_vals)), "r_Rs_max": float(max(r_vals)),
            "n_scans": len(rows), "U_par_med_kms": u_med,
            "beta_med": b_st["median"], "Kn_T_med": kn_st["median"],
            "q_q0_med": q_st["median"], "q_q0_q25": q_st["q25"], "q_q0_q75": q_st["q75"],
            "fwhm_deg_med": fw_st["median"], "fwhm_q25": fw_st["q25"], "fwhm_q75": fw_st["q75"],
            "sunward_deficit_med": df_st["median"] if df_st else None,
            "v_dc_med": vd_st["median"] if vd_st else None,
        }
        psp_pad_summary.append(srow)
        print(f"    {tag:8s} (r={r_med:4.1f} [{min(r_vals):.2f}-{max(r_vals):.2f}] Rs, N={len(rows):3d}, U_par={u_med:+.0f} km/s): "
              f"beta={b_st['median']:.3f}, Kn_T={kn_st['median']:.2f} | "
              f"q/q0={q_st['median']:.4f} [{q_st['q25']:.4f}-{q_st['q75']:.4f}], FWHM={fw_st['median']:4.1f} deg, "
              f"deficit={srow['sunward_deficit_med']:.3f}, v_dc={srow['v_dc_med']:+.4f}")

    out["psp_near_sun"] = {
        "n_bg_1min": int(len(bg_arr)), "radial_profile": psp_radial,
        "n_pad_scans": int(len(all_pad_rows)), "pad_radial_windows": psp_pad_summary,
    }

    with open(os.path.join(SCRIPT_DIR, "stage3_wind_psp_observations.json"), "w") as f:
        json.dump(out, f, indent=2)

    # Export compact CSV tables
    with open(os.path.join(SCRIPT_DIR, "table_wind_1au_binned.csv"), "w", newline="") as f:
        cols = ["kn_lo", "kn_hi", "Kn_T_med", "n", "beta_med", "q_q0_med", "q_q0_q25", "q_q0_q75"]
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for r in wind_by_kn:
            w.writerow({k: r[k] for k in cols})

    with open(os.path.join(SCRIPT_DIR, "table_psp_radial_obs.csv"), "w", newline="") as f:
        cols = ["r_lo", "r_hi", "r_med", "n", "ne_med", "Tc_med", "B_med", "Usw_med", "beta_med", "Kn_T_med",
                "frac_beta_ge_0p3", "frac_beta_ge_0p5", "frac_beta_ge_1p0"]
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for r in psp_radial:
            w.writerow({k: r[k] for k in cols})

    print(f"\nStage 3 observations completed in {time.time()-t0:.1f}s -> {os.path.join(SCRIPT_DIR, 'stage3_wind_psp_observations.json')}")


if __name__ == "__main__":
    run_stage3_observations()
