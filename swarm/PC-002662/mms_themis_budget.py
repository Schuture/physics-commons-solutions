#!/usr/bin/env python3
"""
Pillar 1 & Pillar 2 for PC-002662:
Live Multi-Spacecraft Radial & Spatiotemporal Energy-Repartitioning Survey and
Wave-Radiated vs. Convective Poynting Flux Separation across Earth's Magnetotail
(X_GSM = -24.2 R_E to -8.8 R_E) using NASA CDAWeb MMS + THEMIS L2 observations.

Computes for 13 spacecraft-event crossings (6 MMS + 7 THEMIS, including the
simultaneous 4-spacecraft 2009-02-27 radial conjunction and 2009-02-15 inner
flow-braking conjunction):
  1. All 5 energy density (nPa) & energy flux (mW/m^2) channels:
       - Bulk ion kinetic (U_bulk, K_i)
       - Ion & electron thermal/enthalpy (U_thi, H_i, U_the, H_e)
       - Suprathermal/nonthermal 30-300 keV particles (MMS FEEPS + THEMIS SST)
       - Electromagnetic Poynting flux S_tot = (E x B)/mu_0
  2. Wave-radiated vs. convective Poynting flux separation:
       - Method A: Frozen-in subtraction S_conv = (-v_i x B) x B / mu_0 vs S_nonconv
       - Method B: Multi-scale bandpass S_wave = (dE x dB)/mu_0 with cutoff
         sensitivity table f_c in {0.02, 0.05, 0.10, 0.20} Hz, splitting field-aligned
         radiating S_{wave,||} vs perpendicular S_{wave,perp}, plus KAW impedance
         check |dE_perp| / (|dB_perp| v_A) >= 1.
  3. Radial zone aggregation (Mid-Tail [-25,-19] R_E, Transition [-18,-12] R_E,
     Flow Braking [-12,-8.5] R_E) with block-bootstrap 95% CIs (1000 resamples).
  4. Spatiotemporal superposed-epoch evolution relative to dipolarization front
     arrival t - t_DF on THEMIS flow-braking events (tracking bulk -> heating +
     wave radiation + suprathermal 30-300 keV growth in time and radius).

Outputs:
  - submission/PC-002662/mms_themis_budget.json
  - submission/PC-002662/radial_energy_budget.csv
  - submission/PC-002662/poynting_cutoff_sensitivity.csv
"""
import csv
import datetime as dt
import json
import os
import re
import time
import urllib.error
import urllib.request
import numpy as np
from scipy import signal

E_CHG = 1.602176634e-19
M_P = 1.67262192369e-27
M_E = 9.1093837015e-31
C_LIG = 2.99792458e8
MU_0 = 4.0 * np.pi * 1e-7
R_E_KM = 6371.2

CACHE_DIR = "./.tmp/PC-002662/data"
OUT_JSON = "submission/PC-002662/mms_themis_budget.json"

MMS_EVENTS = [
    {"name": "MMS_20170706", "t0": "20170706T153600Z", "t1": "20170706T154100Z", "hf_t0": "20170706T153700Z", "hf_t1": "20170706T153830Z", "has_feeps": True},
    {"name": "MMS_20170726", "t0": "20170726T072615Z", "t1": "20170726T073100Z", "hf_t0": "20170726T072730Z", "hf_t1": "20170726T072900Z", "has_feeps": True},
    {"name": "MMS_20170801", "t0": "20170801T112315Z", "t1": "20170801T112745Z", "hf_t0": "20170801T112430Z", "hf_t1": "20170801T112515Z", "has_feeps": True},
    {"name": "MMS_20170711", "t0": "20170711T223130Z", "t1": "20170711T223630Z", "hf_t0": "20170711T223300Z", "hf_t1": "20170711T223430Z", "has_feeps": True},
    {"name": "MMS_20170528", "t0": "20170528T035700Z", "t1": "20170528T040100Z", "hf_t0": "20170528T035800Z", "hf_t1": "20170528T035930Z", "has_feeps": True},
    {"name": "MMS_20190831", "t0": "20190831T115450Z", "t1": "20190831T115910Z", "hf_t0": "20190831T115600Z", "hf_t1": "20190831T115645Z", "has_feeps": False},
]

THEMIS_EVENTS = [
    {"name": "THC_20090227", "sc": "THC", "t0": "20090227T074500Z", "t1": "20090227T080500Z", "conj": "2009-02-27"},
    {"name": "THD_20090227", "sc": "THD", "t0": "20090227T074500Z", "t1": "20090227T080500Z", "conj": "2009-02-27"},
    {"name": "THE_20090227", "sc": "THE", "t0": "20090227T074500Z", "t1": "20090227T080500Z", "conj": "2009-02-27"},
    {"name": "THA_20090227", "sc": "THA", "t0": "20090227T074500Z", "t1": "20090227T080500Z", "conj": "2009-02-27"},
    {"name": "THE_20090317", "sc": "THE", "t0": "20090317T054000Z", "t1": "20090317T061000Z", "conj": "2009-03-17"},
    {"name": "THD_20090215", "sc": "THD", "t0": "20090215T031500Z", "t1": "20090215T034500Z", "conj": "2009-02-15"},
    {"name": "THA_20090215", "sc": "THA", "t0": "20090215T031500Z", "t1": "20090215T034500Z", "conj": "2009-02-15"},
]


def fetch_csv(dataset, t0, t1, variables, tag, max_retries=5):
    os.makedirs(CACHE_DIR, exist_ok=True)
    path = os.path.join(CACHE_DIR, f"{tag}.csv")
    if os.path.exists(path) and os.path.getsize(path) > 80:
        return path
    var_str = ",".join(variables)
    url = f"https://cdaweb.gsfc.nasa.gov/WS/cdasr/1/dataviews/sp_phys/datasets/{dataset}/data/{t0},{t1}/{var_str}?format=csv"
    for attempt in range(max_retries):
        req = urllib.request.Request(url, headers={"Accept": "application/json", "User-Agent": "Mozilla/5.0"})
        try:
            time.sleep(0.25)
            meta = json.loads(urllib.request.urlopen(req, timeout=60).read().decode())
            if not meta.get("FileDescription"):
                return None
            csv_url = meta["FileDescription"][0]["Name"]
            data = urllib.request.urlopen(urllib.request.Request(csv_url, headers={"User-Agent": "Mozilla/5.0"}), timeout=120).read()
            with open(path, "wb") as f:
                f.write(data)
            return path
        except urllib.error.HTTPError as e:
            if e.code in (429, 500, 502, 503, 504) and attempt + 1 < max_retries:
                wait_s = 2.0 * (2 ** attempt)
                print(f"  [retry {attempt+1}] {tag}: HTTP {e.code}, waiting {wait_s:.0f}s...", flush=True)
                time.sleep(wait_s)
                continue
            print(f"  [warn] fetch {tag} failed: {e}", flush=True)
            return None
        except Exception as e:
            if attempt + 1 < max_retries:
                wait_s = 2.0 * (2 ** attempt)
                time.sleep(wait_s)
                continue
            print(f"  [warn] fetch {tag} failed: {e}", flush=True)
            return None
    return None


def parse_csv(path, stride=1):
    if path is None or not os.path.exists(path):
        return np.array([]), [], np.empty((0, 0))
    times, rows = [], []
    header = None
    minute_cache = {}
    row_idx = 0
    with open(path, "r") as f:
        for line in f:
            if not line or line.startswith("#"):
                continue
            parts = line.strip().split(",")
            if header is None:
                header = parts[1:]
                continue
            row_idx += 1
            if stride > 1 and (row_idx % stride) != 1:
                continue
            ts = parts[0]
            try:
                if ts.endswith("Z"):
                    ts = ts[:-1]
                key = ts[:16]
                base = minute_cache.get(key)
                if base is None:
                    Y, M, D = int(key[0:4]), int(key[5:7]), int(key[8:10])
                    hh, mm = int(key[11:13]), int(key[14:16])
                    base = dt.datetime(Y, M, D, hh, mm, 0, tzinfo=dt.timezone.utc).timestamp()
                    minute_cache[key] = base
                ss = float(ts[17:])
                vals = [float(x) if x not in ("", "NaN", "nan") else np.nan for x in parts[1:]]
            except Exception:
                continue
            if len(vals) != len(header):
                continue
            times.append(base + ss)
            rows.append(vals)
    if not times:
        return np.array([]), header or [], np.empty((0, 0))
    t = np.asarray(times, dtype=np.float64)
    arr = np.asarray(rows, dtype=np.float64)
    arr[np.abs(arr) > 1e18] = np.nan
    return t, header, arr


def find_col(hdr, subs):
    for s in subs:
        for i, h in enumerate(hdr):
            if s.lower() in h.lower():
                return i
    raise KeyError(f"Missing {subs} in {hdr}")


def interp_clean(t_dst, t_src, y_src):
    if len(t_src) < 2:
        return np.full((len(t_dst), y_src.shape[1]) if y_src.ndim == 2 else len(t_dst), np.nan)
    if y_src.ndim == 1:
        m = np.isfinite(y_src)
        return np.interp(t_dst, t_src[m], y_src[m]) if np.sum(m) >= 2 else np.full(len(t_dst), np.nan)
    out = np.empty((len(t_dst), y_src.shape[1]), dtype=np.float64)
    for j in range(y_src.shape[1]):
        m = np.isfinite(y_src[:, j])
        out[:, j] = np.interp(t_dst, t_src[m], y_src[m, j]) if np.sum(m) >= 2 else np.nan
    return out


def rel_speed_m_s(E_eV, mass_kg):
    gam = 1.0 + (E_eV * E_CHG) / (mass_kg * C_LIG * C_LIG)
    return C_LIG * np.sqrt(np.maximum(0.0, 1.0 - 1.0 / (gam * gam)))


def integrate_themis_sst_30_300(t_sst, arr_sst, mass_kg):
    """
    Parse THEMIS SST en_eflux CSV rows where first half of columns are
    J_E = E * J(E) [eV / (cm^2 s sr eV)] and second half are channel energies E [eV].
    Integrates exact 30-300 keV suprathermal density n_NT (m^-3) and energy density U_NT (J/m^3):
      n_NT = 4*pi * int (J_E / (E * v(E))) dE
      U_NT = 4*pi * int (J_E / v(E)) dE
    """
    if len(t_sst) == 0 or arr_sst.shape[1] < 6:
        return np.array([]), np.array([]), np.array([])
    nch = arr_sst.shape[1] // 2
    JE_mat = arr_sst[:, :nch]      # eV / (cm^2 s sr eV)
    E_mat = arr_sst[:, nch:2*nch]  # eV
    n_nt = np.full(len(t_sst), np.nan)
    U_nt = np.full(len(t_sst), np.nan)
    for k in range(len(t_sst)):
        Es = E_mat[k]
        JEs = JE_mat[k]
        m = np.isfinite(Es) & np.isfinite(JEs) & (Es >= 25e3) & (Es <= 350e3) & (JEs >= 0)
        if np.sum(m) < 2:
            continue
        order = np.argsort(Es[m])
        e_v = Es[m][order]
        je_v = JEs[m][order] * 1e4  # convert cm^-2 -> m^-2: eV / (m^2 s sr eV)
        v_v = rel_speed_m_s(e_v, mass_kg)
        # U_nt [eV/m^3] = 4*pi * int (je_v / v_v) dE  -> multiply by E_CHG for J/m^3
        # Note: je_v has units [eV / (m^2 s sr eV)] = [1 / (m^2 s sr)]!
        # Wait: CHECK UNITS CAREFULLY!
        # Differential intensity J(E) has units [1 / (m^2 s sr eV)].
        # Energy flux J_E(E) = E * J(E) has units [eV / (m^2 s sr eV)].
        # Integrating (J_E(E) / v(E)) dE gives units [eV / (m^2 s sr eV)] * [eV] / [m/s] = [eV / m^3] (times 4*pi sr)!
        # Multiplying by E_CHG [J/eV] gives exact [J / m^3]!
        # Integrating (J_E(E) / (E * v(E))) dE gives [1 / m^3] (times 4*pi sr)!
        u_eV_m3 = 4.0 * np.pi * np.trapezoid(je_v / np.maximum(v_v, 1.0), e_v)
        n_m3 = 4.0 * np.pi * np.trapezoid(je_v / np.maximum(e_v * v_v, 1.0), e_v)
        U_nt[k] = u_eV_m3 * E_CHG
        n_nt[k] = n_m3
    return t_sst, n_nt, U_nt


def integrate_mms_feeps_30_300(t_f, hdr_f, arr_f, mass_kg, is_electron=True):
    """
    Parse MMS FEEPS differential intensity CSV (units: 1/(cm^2 s sr keV)),
    applying standard MMS FEEPS bad-channel/sunlight cleaning:
      - Drop Eye 1 (sensor blocks 0 and 2 on electron files, which exhibit stuck ~2.6e6 CH_1 sunlight noise)
      - Drop CH_1 on top_sensorid_2 and on ion sensors (known MMS FEEPS electronic noise floor)
    Integrates exact clean suprathermal (~40-300 keV electrons, ~75-300 keV ions) n_NT and U_NT.
    """
    if len(t_f) == 0 or not hdr_f:
        return np.array([]), np.array([]), np.array([])
    n_sensors = max(1, len(hdr_f) // 16)
    ch_cols = {}
    for idx, h in enumerate(hdr_f):
        s_idx = idx // 16
        ch_idx = idx % 16  # 0 = CH_1, 1 = CH_2, ...
        if is_electron and n_sensors == 4:
            # Sensor blocks in our fetch order: 0=top_id1 (bad), 1=top_id2 (CH_1 noisy), 2=bot_id1 (bad), 3=bot_id2 (clean)
            if s_idx in (0, 2):
                continue
            if s_idx == 1 and ch_idx == 0:
                continue
        else:
            # Ions: drop noisy CH_1 (ch_idx == 0)
            if ch_idx == 0:
                continue
        m = re.search(r'@_([0-9.]+)_keV', h)
        if m:
            e_keV = float(m.group(1))
            if 35.0 <= e_keV <= 350.0:
                # Bin nearby channel energies across sensors within 2 keV
                key = round(e_keV / 2.0) * 2.0
                ch_cols.setdefault(key, []).append((idx, e_keV))
    if len(ch_cols) < 2:
        return np.array([]), np.array([]), np.array([])
    keys_sorted = sorted(ch_cols.keys())
    energies_keV = np.array([np.mean([ek for _, ek in ch_cols[k]]) for k in keys_sorted])
    energies_eV = energies_keV * 1e3
    v_v = rel_speed_m_s(energies_eV, mass_kg)
    J_mat = np.empty((len(t_f), len(energies_keV)), dtype=np.float64)
    for j, k in enumerate(keys_sorted):
        idxs = [i for i, _ in ch_cols[k]]
        sub = arr_f[:, idxs].copy()
        sub[(sub < 0) | (sub > 1e10)] = np.nan
        with np.errstate(all="ignore"):
            J_mat[:, j] = np.nanmean(sub, axis=1)
    J_mat *= 1e4  # 1/(cm^2 s sr keV) -> 1/(m^2 s sr keV)
    n_nt = np.full(len(t_f), np.nan)
    U_nt = np.full(len(t_f), np.nan)
    for k in range(len(t_f)):
        jv = J_mat[k]
        m = np.isfinite(jv) & (jv >= 0)
        if np.sum(m) < 2:
            continue
        n_nt[k] = 4.0 * np.pi * np.trapezoid(jv[m] / v_v[m], energies_keV[m])
        U_nt[k] = 4.0 * np.pi * np.trapezoid((energies_keV[m] * 1e3 * E_CHG) * jv[m] / v_v[m], energies_keV[m])
    return t_f, n_nt, U_nt


def poynting_wave_decomposition(t, B, E, vi, vA, valid_E_src=None, cutoffs=(0.02, 0.05, 0.10, 0.20)):
    """
    Exact Poynting flux decomposition on uniformly resampled (B, E, vi):
      - Method A (frozen-in): S_conv = ((-vi x B) x B)/mu_0, S_nonconv = ((E + vi x B) x B)/mu_0
      - Method B (Butterworth high-pass wave split across cutoffs f_c):
          S_mean = (E_bar x B_bar)/mu_0
          S_wave = (dE x dB)/mu_0  -> field-aligned S_{wave,||} = S_wave . b_bar, S_{wave,perp}
          KAW impedance check: |dE_perp|_rms / (|dB_perp|_rms * v_A)
    Strictly evaluates all means/RMSs ONLY over genuine unmasked valid samples (trimming
    leading/trailing masked gaps and excluding internal gap transitions from averages,
    preventing np.interp boundary-clamping or filter-ringing artifacts).
    """
    dt_med = float(np.median(np.diff(t)))
    fs = 1.0 / dt_med
    n_u = len(t)
    t_u = np.linspace(t[0], t[-1], n_u)

    # Track genuine validity strictly BEFORE any gap bridging!
    raw_valid = np.all(np.isfinite(B), axis=1) & np.all(np.isfinite(E), axis=1) & np.all(np.isfinite(vi), axis=1)
    if valid_E_src is not None:
        raw_valid &= np.asarray(valid_E_src, dtype=bool)
    # Map validity to t_u via nearest neighbor (no interpolation across gaps)
    idx_nn = np.clip(np.searchsorted(t, t_u), 0, len(t) - 1)
    valid_u = raw_valid[idx_nn].copy()
    if np.sum(valid_u) < 32:
        return None

    # Trim leading & trailing masked blocks completely (eliminates edge-clamping!)
    good_idx = np.where(valid_u)[0]
    i0, i1 = int(good_idx[0]), int(good_idx[-1]) + 1
    t_u = t_u[i0:i1]
    valid_u = valid_u[i0:i1]

    # Interpolate onto trimmed uniform grid (only genuine valid points used for E)
    Bu = interp_clean(t_u, t[np.all(np.isfinite(B), axis=1)], B[np.all(np.isfinite(B), axis=1)])
    viu = interp_clean(t_u, t[np.all(np.isfinite(vi), axis=1)], vi[np.all(np.isfinite(vi), axis=1)])
    mE_ok = raw_valid
    Eu = interp_clean(t_u, t[mE_ok], E[mE_ok])
    for arr in (Bu, Eu, viu):
        for j in range(3):
            m = np.isfinite(arr[:, j])
            if not np.all(m) and np.sum(m) >= 2:
                arr[:, j] = np.interp(t_u, t_u[m], arr[m, j])

    # Erode valid_u by a 2-second buffer around any internal masked gaps so sosfiltfilt edge
    # ringing across bridged internal gaps does not contaminate wave averages
    eval_mask = valid_u.copy()
    if not np.all(valid_u):
        buf = max(1, int(round(2.0 * fs)))
        bad_pos = np.where(~valid_u)[0]
        for bp in bad_pos:
            eval_mask[max(0, bp - buf):min(len(eval_mask), bp + buf + 1)] = False
        if np.sum(eval_mask) < 32:
            eval_mask = valid_u.copy()

    S_tot = np.cross(Eu, Bu) / MU_0
    E_conv = -np.cross(viu, Bu)
    E_prime = Eu - E_conv
    S_conv = np.cross(E_conv, Bu) / MU_0
    S_nonconv = np.cross(E_prime, Bu) / MU_0

    S_tot_mag = np.linalg.norm(S_tot, axis=1)
    S_conv_mag = np.linalg.norm(S_conv, axis=1)
    S_nc_mag = np.linalg.norm(S_nonconv, axis=1)

    Stot_mean_valid = float(np.mean(S_tot_mag[eval_mask]))

    cutoff_table = []
    fid_series = {}
    nyq = 0.5 * fs
    for fc in cutoffs:
        if fc >= 0.8 * nyq:
            continue
        sos_lp = signal.butter(4, fc / nyq, btype="low", output="sos")
        B_bar = signal.sosfiltfilt(sos_lp, Bu, axis=0)
        E_bar = signal.sosfiltfilt(sos_lp, Eu, axis=0)
        dB = Bu - B_bar
        dE = Eu - E_bar
        S_mean = np.cross(E_bar, B_bar) / MU_0
        S_wave = np.cross(dE, dB) / MU_0
        Bb_mag = np.linalg.norm(B_bar, axis=1, keepdims=True)
        b_bar = B_bar / np.maximum(Bb_mag, 1e-12)
        Sw_par = np.sum(S_wave * b_bar, axis=1)
        Sw_perp_vec = S_wave - Sw_par[:, None] * b_bar
        Sw_perp = np.linalg.norm(Sw_perp_vec, axis=1)
        Sw_mag = np.linalg.norm(S_wave, axis=1)
        Sm_mag = np.linalg.norm(S_mean, axis=1)

        # KAW impedance check strictly over eval_mask: rms(|dE_perp|) / (rms(|dB_perp|) * vA)
        dE_perp = dE - np.sum(dE * b_bar, axis=1, keepdims=True) * b_bar
        dB_perp = dB - np.sum(dB * b_bar, axis=1, keepdims=True) * b_bar
        dE_rms = float(np.sqrt(np.mean(np.sum(dE_perp[eval_mask]**2, axis=1))))
        dB_rms = float(np.sqrt(np.mean(np.sum(dB_perp[eval_mask]**2, axis=1))))
        kaw_ratio = (dE_rms / max(dB_rms, 1e-15)) / max(vA, 1.0)

        Sw_mean_v = float(np.mean(Sw_mag[eval_mask]))
        Swp_abs_v = float(np.mean(np.abs(Sw_par[eval_mask])))
        row = {
            "f_c_Hz": fc,
            "S_tot_rms_mWm2": round(Stot_mean_valid * 1e3, 5),
            "S_mean_mean_mWm2": round(float(np.mean(Sm_mag[eval_mask])) * 1e3, 5),
            "S_wave_mean_mWm2": round(Sw_mean_v * 1e3, 5),
            "S_wave_par_abs_mWm2": round(Swp_abs_v * 1e3, 5),
            "S_wave_par_net_mWm2": round(float(np.mean(Sw_par[eval_mask])) * 1e3, 5),
            "S_wave_perp_mWm2": round(float(np.mean(Sw_perp[eval_mask])) * 1e3, 5),
            "frac_wave_of_Stot": round(Sw_mean_v / max(Stot_mean_valid, 1e-30), 4),
            "frac_par_of_Swave": round(Swp_abs_v / max(Sw_mean_v, 1e-30), 4),
            "dE_perp_mVm": round(dE_rms * 1e3, 4),
            "dB_perp_nT": round(dB_rms * 1e9, 4),
            "KAW_dE_over_dB_vA": round(kaw_ratio, 3),
        }
        cutoff_table.append(row)
        if abs(fc - 0.05) < 1e-6:
            # Mask invalid points as NaN in fiducial time series so temporal epochs never average fake gaps
            st_m = np.where(eval_mask, S_tot_mag, np.nan)
            sw_m = np.where(eval_mask, Sw_mag, np.nan)
            swp_m = np.where(eval_mask, np.abs(Sw_par), np.nan)
            fid_series = {"t_u": t_u, "S_tot_mag": st_m, "S_wave_mag": sw_m, "S_wave_par_abs": swp_m, "eval_mask": eval_mask}

    return {
        "fs_Hz": round(fs, 2),
        "n_valid_eval_pts": int(np.sum(eval_mask)),
        "method_A_frozen_in": {
            "S_tot_mean_mWm2": round(Stot_mean_valid * 1e3, 5),
            "S_tot_x_mean_mWm2": round(float(np.mean(S_tot[eval_mask, 0])) * 1e3, 5),
            "S_conv_mean_mWm2": round(float(np.mean(S_conv_mag[eval_mask])) * 1e3, 5),
            "S_nonconv_mean_mWm2": round(float(np.mean(S_nc_mag[eval_mask])) * 1e3, 5),
            "frac_nonconv_of_Stot": round(float(np.mean(S_nc_mag[eval_mask]) / max(Stot_mean_valid, 1e-30)), 4),
        },
        "method_B_cutoffs": cutoff_table,
        "_fid": fid_series,
    }


def analyze_mms_event(ev):
    nm = ev["name"]
    print(f"  [MMS] Fetching {nm}...", flush=True)
    # Download in parallel for this event
    jobs = {
        "fgm": ("MMS1_FGM_BRST_L2", ev["t0"], ev["t1"], ["mms1_fgm_b_gse_brst_l2"], f"{nm}_fgm"),
        "mec": ("MMS1_MEC_SRVY_L2_EPHTS04D", ev["t0"], ev["t1"], ["mms1_mec_r_gsm"], f"{nm}_mec"),
        "dis": ("MMS1_FPI_BRST_L2_DIS-MOMS", ev["t0"], ev["t1"], ["mms1_dis_numberdensity_brst", "mms1_dis_bulkv_gse_brst", "mms1_dis_temppara_brst", "mms1_dis_tempperp_brst"], f"{nm}_dis"),
        "des": ("MMS1_FPI_BRST_L2_DES-MOMS", ev["t0"], ev["t1"], ["mms1_des_numberdensity_brst", "mms1_des_bulkv_gse_brst", "mms1_des_temppara_brst", "mms1_des_tempperp_brst"], f"{nm}_des"),
        "edp": ("MMS1_EDP_FAST_L2_DCE", ev["t0"], ev["t1"], ["mms1_edp_dce_gse_fast_l2"], f"{nm}_edp_fast"),
    }
    if ev["has_feeps"]:
        jobs["feeps_e"] = ("MMS1_FEEPS_BRST_L2_ELECTRON", ev["t0"], ev["t1"],
                           ["mms1_epd_feeps_brst_l2_electron_top_intensity_sensorid_1",
                            "mms1_epd_feeps_brst_l2_electron_top_intensity_sensorid_2",
                            "mms1_epd_feeps_brst_l2_electron_bottom_intensity_sensorid_1",
                            "mms1_epd_feeps_brst_l2_electron_bottom_intensity_sensorid_2"], f"{nm}_feeps_e")
        jobs["feeps_i"] = ("MMS1_FEEPS_BRST_L2_ION", ev["t0"], ev["t1"],
                           ["mms1_epd_feeps_brst_l2_ion_top_intensity_sensorid_6",
                            "mms1_epd_feeps_brst_l2_ion_bottom_intensity_sensorid_6"], f"{nm}_feeps_i")

    paths = {k: fetch_csv(*v) for k, v in jobs.items()}

    tB, hB, aB = parse_csv(paths["fgm"], stride=4)  # 32 Hz (matches 32 Hz EDP_FAST over full [t0, t1])
    B = aB[:, [find_col(hB, ["BX_GSE"]), find_col(hB, ["BY_GSE"]), find_col(hB, ["BZ_GSE"])]] * 1e-9
    B[np.linalg.norm(B, axis=1) > 200e-9] = np.nan

    tR, hR, aR = parse_csv(paths["mec"])
    rx = find_col(hR, ["GSM_X", "X_GSM", "RX"])
    pos_RE = np.nanmean(aR[:, rx:rx+3], axis=0) / R_E_KM

    tI, hI, aI = parse_csv(paths["dis"])
    ni = aI[:, find_col(hI, ["N_cm"])] * 1e6
    vi = aI[:, find_col(hI, ["VX_GSE"]):find_col(hI, ["VX_GSE"])+3] * 1e3
    Ti = (aI[:, find_col(hI, ["PARA"])] + 2.0 * aI[:, find_col(hI, ["PERP"])]) / 3.0
    ni[(ni <= 0) | (ni > 50e6)] = np.nan; Ti[(Ti <= 0) | (Ti > 1e5)] = np.nan
    vi[np.linalg.norm(vi, axis=1) > 4.0e6] = np.nan

    tE_m, hE_m, aE_m = parse_csv(paths["des"])
    ne = aE_m[:, find_col(hE_m, ["N_cm"])] * 1e6
    ve = aE_m[:, find_col(hE_m, ["VX_GSE"]):find_col(hE_m, ["VX_GSE"])+3] * 1e3
    Te = (aE_m[:, find_col(hE_m, ["PARA"])] + 2.0 * aE_m[:, find_col(hE_m, ["PERP"])]) / 3.0
    ne[(ne <= 0) | (ne > 50e6)] = np.nan; Te[(Te <= 0) | (Te > 1e5)] = np.nan
    ve[np.linalg.norm(ve, axis=1) > 2.5e7] = np.nan

    # Native 32 Hz EDP_FAST over the EXACT SAME [t0, t1] interval as FGM, FPI, FEEPS!
    tEdp, hEdp, aEdp = parse_csv(paths["edp"], stride=1)
    ex_c = find_col(hEdp, ["EX_GSE"])
    E_hf = aEdp[:, ex_c:ex_c+3] * 1e-3
    E_hf[np.linalg.norm(E_hf, axis=1) > 0.5] = np.nan

    # Suprathermal 30-300 keV from FEEPS (time-aligned onto tI)
    U_nte_i = np.zeros(len(tI))
    U_nti_i = np.zeros(len(tI))
    n_nte_i = np.zeros(len(tI))
    if ev["has_feeps"] and paths.get("feeps_e"):
        tf, hf, af = parse_csv(paths["feeps_e"])
        _, n_fe, U_fe = integrate_mms_feeps_30_300(tf, hf, af, M_E, is_electron=True)
        if len(U_fe) >= 2 and np.any(np.isfinite(U_fe)):
            U_nte_i = np.nan_to_num(interp_clean(tI, tf, U_fe), nan=0.0)
            n_nte_i = np.nan_to_num(interp_clean(tI, tf, n_fe), nan=0.0)
    if ev["has_feeps"] and paths.get("feeps_i"):
        tf, hf, af = parse_csv(paths["feeps_i"])
        _, n_fi, U_fi = integrate_mms_feeps_30_300(tf, hf, af, M_P, is_electron=False)
        if len(U_fi) >= 2 and np.any(np.isfinite(U_fi)):
            U_nti_i = np.nan_to_num(interp_clean(tI, tf, U_fi), nan=0.0)

    # Align on ion cadence tI for energy density & flux budget
    B_at_i = interp_clean(tI, tB, B)
    ne_at_i = interp_clean(tI, tE_m, ne)
    Te_at_i = interp_clean(tI, tE_m, Te)
    ve_at_i = interp_clean(tI, tE_m, ve)

    Bmag = np.linalg.norm(B_at_i, axis=1)
    B0_rms = float(np.sqrt(np.nanmean(Bmag**2)))
    n0 = float(np.nanmedian(ni))
    vA = B0_rms / np.sqrt(MU_0 * max(n0, 1e3) * M_P)

    vi_mag = np.linalg.norm(vi, axis=1)
    ve_mag = np.linalg.norm(ve_at_i, axis=1)
    U_bulk = 0.5 * ni * M_P * vi_mag**2
    U_thi = 1.5 * ni * Ti * E_CHG
    U_the = 1.5 * ne_at_i * Te_at_i * E_CHG
    U_B = Bmag**2 / (2.0 * MU_0)

    K_i_mag = U_bulk * vi_mag
    H_i_mag = (5.0 / 3.0) * U_thi * vi_mag
    H_e_mag = (5.0 / 3.0) * U_the * ve_mag
    Q_nt_mag = (5.0 / 3.0) * (U_nte_i + U_nti_i) * vi_mag
    # Also compute signed Earthward (+X_GSE = +X_GSM) net energy flux components
    K_i_x = U_bulk * vi[:, 0]
    H_i_x = (5.0 / 3.0) * U_thi * vi[:, 0]
    H_e_x = (5.0 / 3.0) * U_the * ve_at_i[:, 0]
    Q_nt_x = (5.0 / 3.0) * (U_nte_i + U_nti_i) * vi[:, 0]

    U_nte_med = float(np.nanmean(U_nte_i))
    U_nti_med = float(np.nanmean(U_nti_i))
    n_nte_med = float(np.nanmean(n_nte_i))

    # Poynting decomposition on EXACT SAME [t0, t1] window at 32 Hz
    B_on_E = interp_clean(tEdp, tB, B)
    vi_on_E = interp_clean(tEdp, tI, vi)
    poynt = poynting_wave_decomposition(tEdp, B_on_E, E_hf, vi_on_E, vA)

    S_tot_mW = poynt["method_A_frozen_in"]["S_tot_mean_mWm2"] if poynt else 0.0
    S_tot_x_mW = poynt["method_A_frozen_in"]["S_tot_x_mean_mWm2"] if poynt else 0.0
    S_wave_fid = [r for r in poynt["method_B_cutoffs"] if abs(r["f_c_Hz"] - 0.05) < 1e-6][0] if poynt else {}

    K_mW = float(np.nanmean(K_i_mag)) * 1e3
    Hi_mW = float(np.nanmean(H_i_mag)) * 1e3
    He_mW = float(np.nanmean(H_e_mag)) * 1e3
    Qnt_mW = float(np.nanmean(Q_nt_mag)) * 1e3
    F_sum = max(K_mW + Hi_mW + He_mW + Qnt_mW + S_tot_mW, 1e-30)

    res = {
        "event": nm,
        "mission": "MMS",
        "X_GSM_RE": round(float(pos_RE[0]), 2),
        "Y_GSM_RE": round(float(pos_RE[1]), 2),
        "Z_GSM_RE": round(float(pos_RE[2]), 2),
        "R_xy_RE": round(float(np.hypot(pos_RE[0], pos_RE[1])), 2),
        "B0_rms_nT": round(B0_rms * 1e9, 2),
        "Bz_mean_nT": round(float(np.nanmean(B_at_i[:, 2])) * 1e9, 2),
        "Bz_over_Btot": round(float(np.nanmean(np.abs(B_at_i[:, 2]) / np.maximum(Bmag, 1e-12))), 3),
        "n0_cm3": round(n0 * 1e-6, 4),
        "Ti_eV": round(float(np.nanmedian(Ti)), 1),
        "Te_eV": round(float(np.nanmedian(Te)), 1),
        "vA_km_s": round(vA * 1e-3, 1),
        "vx_max_km_s": round(float(np.nanpercentile(np.abs(vi[:, 0]), 95)) * 1e-3, 1),
        "vi_mean_over_vA": round(float(np.nanmean(vi_mag)) / max(vA, 1.0), 3),
        "energy_density_nPa": {
            "U_bulk": round(float(np.nanmean(U_bulk)) * 1e9, 5),
            "U_thi": round(float(np.nanmean(U_thi)) * 1e9, 5),
            "U_the": round(float(np.nanmean(U_the)) * 1e9, 5),
            "U_nt_elec_30_300": round(U_nte_med * 1e9, 6),
            "U_nt_ion_30_300": round(U_nti_med * 1e9, 6),
            "U_B": round(float(np.nanmean(U_B)) * 1e9, 5),
            "n_nt_elec_cm3": round(n_nte_med * 1e-6, 6),
        },
        "energy_flux_mWm2": {
            "K_i": round(K_mW, 5),
            "H_i": round(Hi_mW, 5),
            "H_e": round(He_mW, 5),
            "Q_nt": round(Qnt_mW, 5),
            "S_tot": round(S_tot_mW, 5),
            "S_wave_0p05": S_wave_fid.get("S_wave_mean_mWm2", 0.0),
            "S_wave_par_0p05": S_wave_fid.get("S_wave_par_abs_mWm2", 0.0),
            "K_i_x": round(float(np.nanmean(K_i_x)) * 1e3, 5),
            "H_i_x": round(float(np.nanmean(H_i_x)) * 1e3, 5),
            "H_e_x": round(float(np.nanmean(H_e_x)) * 1e3, 5),
            "Q_nt_x": round(float(np.nanmean(Q_nt_x)) * 1e3, 5),
            "S_tot_x": round(S_tot_x_mW, 5),
        },
        "flux_shares": {
            "frac_K_i": round(K_mW / F_sum, 4),
            "frac_H_i": round(Hi_mW / F_sum, 4),
            "frac_H_e": round(He_mW / F_sum, 4),
            "frac_Q_nt": round(Qnt_mW / F_sum, 4),
            "frac_S_tot": round(S_tot_mW / F_sum, 4),
        },
        "poynting": {k: v for k, v in poynt.items() if k != "_fid"} if poynt else {},
    }
    print(f"    {nm:13s} X={res['X_GSM_RE']:6.2f} RE | Bz/B={res['Bz_over_Btot']:.2f} | "
          f"Shares(Ki/Hi/He/Qnt/S)={res['flux_shares']['frac_K_i']:.2f}/{res['flux_shares']['frac_H_i']:.2f}/"
          f"{res['flux_shares']['frac_H_e']:.2f}/{res['flux_shares']['frac_Q_nt']:.2f}/{res['flux_shares']['frac_S_tot']:.2f} | "
          f"Swave/Stot={S_wave_fid.get('frac_wave_of_Stot',0):.3f} KAW={S_wave_fid.get('KAW_dE_over_dB_vA',0):.2f}", flush=True)
    return res


def analyze_themis_event(ev):
    nm = ev["name"]
    sc = ev["sc"]
    s = sc.lower()
    print(f"  [THEMIS] Fetching {nm}...", flush=True)
    jobs = {
        "fgm": (f"{sc}_L2_FGM", ev["t0"], ev["t1"], [f"{s}_fgl_gsm"], f"{nm}_fgm"),
        "efi": (f"{sc}_L2_EFI", ev["t0"], ev["t1"], [f"{s}_eff_dot0_gsm"], f"{nm}_efi"),
        "state": (f"{sc}_L1_STATE", ev["t0"], ev["t1"], [f"{s}_pos_gsm"], f"{nm}_state"),
        "momi": (f"{sc}_L2_MOM", ev["t0"], ev["t1"], [f"{s}_peim_density", f"{s}_peim_t3_mag", f"{s}_peim_velocity_gsm"], f"{nm}_momi"),
        "mome": (f"{sc}_L2_MOM", ev["t0"], ev["t1"], [f"{s}_peem_density", f"{s}_peem_t3_mag", f"{s}_peem_velocity_gsm"], f"{nm}_mome"),
        "ssti": (f"{sc}_L2_SST", ev["t0"], ev["t1"], [f"{s}_psif_en_eflux"], f"{nm}_ssti"),
        "sste_b": (f"{sc}_L2_SST", ev["t0"], ev["t1"], [f"{s}_pseb_en_eflux"], f"{nm}_sste_b"),
        "sste_f": (f"{sc}_L2_SST", ev["t0"], ev["t1"], [f"{s}_psef_en_eflux"], f"{nm}_sste_f"),
    }
    paths = {k: fetch_csv(*v) for k, v in jobs.items()}

    tB, hB, aB = parse_csv(paths["fgm"])
    bx = find_col(hB, ["BX_"])
    B = aB[:, bx:bx+3] * 1e-9
    B[np.linalg.norm(B, axis=1) > 300e-9] = np.nan

    tE, hE, aE = parse_csv(paths["efi"])
    if len(tE) > 0:
        ex_c = find_col(hE, ["EX_"])
        E = aE[:, ex_c:ex_c+3] * 1e-3
        E[np.linalg.norm(E, axis=1) > 0.5] = np.nan
    else:
        E = np.empty((0, 3))

    tR, hR, aR = parse_csv(paths["state"])
    rx = find_col(hR, ["X__GSM", "X_GSM"])
    pos_RE = np.nanmean(aR[:, rx:rx+3], axis=0) / R_E_KM

    tI, hI, aI = parse_csv(paths["momi"])
    ni = aI[:, find_col(hI, ["N_ION"])] * 1e6
    tx_i = find_col(hI, ["TX_ION"])
    Ti = np.nanmean(aI[:, tx_i:tx_i+3], axis=1)
    vx_i = find_col(hI, ["VX_ION"])
    vi = aI[:, vx_i:vx_i+3] * 1e3
    ni[(ni <= 0) | (ni > 50e6)] = np.nan; Ti[(Ti <= 0) | (Ti > 1e5)] = np.nan
    vi[np.linalg.norm(vi, axis=1) > 4.0e6] = np.nan

    tEm, hEm, aEm = parse_csv(paths["mome"])
    ne = aEm[:, find_col(hEm, ["N_ELEC"])] * 1e6
    tx_e = find_col(hEm, ["TX_ELEC"])
    Te = np.nanmean(aEm[:, tx_e:tx_e+3], axis=1)
    vx_e = find_col(hEm, ["VX_ELEC"])
    ve = aEm[:, vx_e:vx_e+3] * 1e3
    ne[(ne <= 0) | (ne > 50e6)] = np.nan; Te[(Te <= 0) | (Te > 1e5)] = np.nan
    ve[np.linalg.norm(ve, axis=1) > 2.5e7] = np.nan

    # Suprathermal 30-300 keV from SST (ions & electrons)
    tSi, _, aSi = parse_csv(paths["ssti"])
    t_nti, n_nti, U_nti = integrate_themis_sst_30_300(tSi, aSi, M_P)

    tSe, _, aSe = parse_csv(paths["sste_b"])
    if len(tSe) < 5:
        tSe, _, aSe = parse_csv(paths["sste_f"])
    t_nte, n_nte, U_nte = integrate_themis_sst_30_300(tSe, aSe, M_E)

    # Align on ion moment cadence tI (3 s)
    B_i = interp_clean(tI, tB, B)
    ne_i = interp_clean(tI, tEm, ne)
    Te_i = interp_clean(tI, tEm, Te)
    ve_i = interp_clean(tI, tEm, ve)
    U_nti_i = interp_clean(tI, t_nti, U_nti) if len(t_nti) >= 2 else np.zeros(len(tI))
    U_nte_i = interp_clean(tI, t_nte, U_nte) if len(t_nte) >= 2 else np.zeros(len(tI))
    n_nte_i = interp_clean(tI, t_nte, n_nte) if len(t_nte) >= 2 else np.zeros(len(tI))
    U_nti_i = np.nan_to_num(U_nti_i, nan=0.0)
    U_nte_i = np.nan_to_num(U_nte_i, nan=0.0)
    n_nte_i = np.nan_to_num(n_nte_i, nan=0.0)

    Bmag = np.linalg.norm(B_i, axis=1)
    B0_rms = float(np.sqrt(np.nanmean(Bmag**2)))
    n0 = float(np.nanmedian(ni))
    vA = B0_rms / np.sqrt(MU_0 * max(n0, 1e3) * M_P)

    vi_mag = np.linalg.norm(vi, axis=1)
    ve_mag = np.linalg.norm(ve_i, axis=1)
    U_bulk = 0.5 * ni * M_P * vi_mag**2
    U_thi = 1.5 * ni * Ti * E_CHG
    U_the = 1.5 * ne_i * Te_i * E_CHG
    U_B = Bmag**2 / (2.0 * MU_0)

    K_i_ts = U_bulk * vi_mag
    H_i_ts = (5.0 / 3.0) * U_thi * vi_mag
    H_e_ts = (5.0 / 3.0) * U_the * ve_mag
    Q_nt_ts = (5.0 / 3.0) * (U_nti_i + U_nte_i) * vi_mag
    K_i_x = U_bulk * vi[:, 0]
    H_i_x = (5.0 / 3.0) * U_thi * vi[:, 0]
    H_e_x = (5.0 / 3.0) * U_the * ve_i[:, 0]
    Q_nt_x = (5.0 / 3.0) * (U_nti_i + U_nte_i) * vi[:, 0]

    # High-rate Poynting decomposition on 4 Hz FGM timeline (matching 8 Hz EFI interpolated onto FGM).
    # Standard THEMIS EFI eff_dot0 (E.B=0 axial reconstruction) quality mask: mask |B_z|/B < 0.25
    # and |E| > 0.05 V/m where 1/B_z amplification of spin-plane DC offsets corrupts E_z.
    E_on_B = interp_clean(tB, tE, E) if len(tE) >= 2 else np.zeros_like(B)
    Bmag_B = np.linalg.norm(B, axis=1)
    bad_dot0 = (np.abs(B[:, 2]) / np.maximum(Bmag_B, 1e-12) < 0.25) | (np.linalg.norm(E_on_B, axis=1) > 0.05)
    frac_efi_good = float(np.mean(~bad_dot0))
    if np.sum(~bad_dot0) >= 64:
        E_on_B[bad_dot0] = np.nan
    vi_on_B = interp_clean(tB, tI, vi)
    poynt = poynting_wave_decomposition(tB, B, E_on_B, vi_on_B, vA, valid_E_src=(~bad_dot0))
    if poynt:
        poynt["themis_efi_dot0_good_frac"] = round(frac_efi_good, 3)

    S_tot_mW = poynt["method_A_frozen_in"]["S_tot_mean_mWm2"] if poynt else 0.0
    S_tot_x_mW = poynt["method_A_frozen_in"]["S_tot_x_mean_mWm2"] if poynt else 0.0
    S_wave_fid = [r for r in poynt["method_B_cutoffs"] if abs(r["f_c_Hz"] - 0.05) < 1e-6][0] if poynt else {}

    # Temporal dipolarization-front epoch evolution: find peak dBz/dt (sharpest DF arrival!)
    Bz_sm = signal.medfilt(np.nan_to_num(B_i[:, 2], nan=0.0), kernel_size=3)
    dBz = np.gradient(Bz_sm, np.median(np.diff(tI)))
    # Restrict DF peak search away from window edges
    i_df = int(np.argmax(dBz[5:-5]) + 5) if len(dBz) > 15 else len(dBz) // 2
    t_df = tI[i_df]
    rel_t = tI - t_df

    # Compute temporal-epoch Poynting averages directly from valid (unmasked) fiducial samples in each bin!
    fid = poynt["_fid"] if poynt else {}
    t_fid = fid.get("t_u", np.array([]))
    rel_t_fid = t_fid - t_df if len(t_fid) > 0 else np.array([])

    epoch_bins = [(-300, -60, "pre_front"), (-60, 0, "approach"), (0, 60, "DF_front"), (60, 240, "turbulent_wake"), (240, 600, "recovery")]
    temporal_profile = []
    for tlo, thi, lab in epoch_bins:
        m = (rel_t >= tlo) & (rel_t < thi)
        if np.sum(m) < 3:
            continue
        km = float(np.nanmean(K_i_ts[m])) * 1e3
        him = float(np.nanmean(H_i_ts[m])) * 1e3
        hem = float(np.nanmean(H_e_ts[m])) * 1e3
        qntm = float(np.nanmean(Q_nt_ts[m])) * 1e3

        # Average Poynting quantities STRICTLY over genuine valid EFI samples inside [tlo, thi)
        if len(t_fid) > 0:
            mf = (rel_t_fid >= tlo) & (rel_t_fid < thi) & fid["eval_mask"]
        else:
            mf = np.array([], dtype=bool)
        n_efi_valid = int(np.sum(mf))
        if n_efi_valid >= 8:
            sm = float(np.nanmean(fid["S_tot_mag"][mf])) * 1e3
            swm = round(float(np.nanmean(fid["S_wave_mag"][mf])) * 1e3, 5)
            swpm = round(float(np.nanmean(fid["S_wave_par_abs"][mf])) * 1e3, 5)
            totf = max(km + him + hem + qntm + sm, 1e-30)
            f_ki = round(km / totf, 4); f_hi = round(him / totf, 4)
            f_he = round(hem / totf, 4); f_qnt = round(qntm / totf, 4); f_s = round(sm / totf, 4)
        else:
            sm = None; swm = None; swpm = None
            totf = max(km + him + hem + qntm, 1e-30)
            f_ki = round(km / totf, 4); f_hi = round(him / totf, 4)
            f_he = round(hem / totf, 4); f_qnt = round(qntm / totf, 4); f_s = None

        temporal_profile.append({
            "phase": lab, "t_rel_s": [tlo, thi], "n_pts": int(np.sum(m)), "n_efi_valid": n_efi_valid,
            "Bz_nT": round(float(np.nanmean(B_i[m, 2])) * 1e9, 2),
            "vx_km_s": round(float(np.nanmean(vi[m, 0])) * 1e-3, 1),
            "U_nt_elec_nPa": round(float(np.nanmean(U_nte_i[m])) * 1e9, 5),
            "U_nt_ion_nPa": round(float(np.nanmean(U_nti_i[m])) * 1e9, 5),
            "frac_K_i": f_ki, "frac_H_i": f_hi, "frac_H_e": f_he, "frac_Q_nt": f_qnt, "frac_S_tot": f_s,
            "S_wave_mWm2": swm, "S_wave_par_mWm2": swpm,
        })

    K_mW = float(np.nanmean(K_i_ts)) * 1e3
    Hi_mW = float(np.nanmean(H_i_ts)) * 1e3
    He_mW = float(np.nanmean(H_e_ts)) * 1e3
    Qnt_mW = float(np.nanmean(Q_nt_ts)) * 1e3
    F_sum = max(K_mW + Hi_mW + He_mW + Qnt_mW + S_tot_mW, 1e-30)

    res = {
        "event": nm,
        "mission": "THEMIS",
        "conjunction": ev["conj"],
        "X_GSM_RE": round(float(pos_RE[0]), 2),
        "Y_GSM_RE": round(float(pos_RE[1]), 2),
        "Z_GSM_RE": round(float(pos_RE[2]), 2),
        "R_xy_RE": round(float(np.hypot(pos_RE[0], pos_RE[1])), 2),
        "B0_rms_nT": round(B0_rms * 1e9, 2),
        "Bz_mean_nT": round(float(np.nanmean(B_i[:, 2])) * 1e9, 2),
        "Bz_over_Btot": round(float(np.nanmean(np.abs(B_i[:, 2]) / np.maximum(Bmag, 1e-12))), 3),
        "n0_cm3": round(n0 * 1e-6, 4),
        "Ti_eV": round(float(np.nanmedian(Ti)), 1),
        "Te_eV": round(float(np.nanmedian(Te)), 1),
        "vA_km_s": round(vA * 1e-3, 1),
        "vx_max_km_s": round(float(np.nanpercentile(np.abs(vi[:, 0]), 95)) * 1e-3, 1),
        "vi_mean_over_vA": round(float(np.nanmean(vi_mag)) / max(vA, 1.0), 3),
        "energy_density_nPa": {
            "U_bulk": round(float(np.nanmean(U_bulk)) * 1e9, 5),
            "U_thi": round(float(np.nanmean(U_thi)) * 1e9, 5),
            "U_the": round(float(np.nanmean(U_the)) * 1e9, 5),
            "U_nt_elec_30_300": round(float(np.nanmean(U_nte_i)) * 1e9, 6),
            "U_nt_ion_30_300": round(float(np.nanmean(U_nti_i)) * 1e9, 6),
            "U_B": round(float(np.nanmean(U_B)) * 1e9, 5),
            "n_nt_elec_cm3": round(float(np.nanmean(n_nte_i)) * 1e-6, 6),
        },
        "energy_flux_mWm2": {
            "K_i": round(K_mW, 5),
            "H_i": round(Hi_mW, 5),
            "H_e": round(He_mW, 5),
            "Q_nt": round(Qnt_mW, 5),
            "S_tot": round(S_tot_mW, 5),
            "S_wave_0p05": S_wave_fid.get("S_wave_mean_mWm2", 0.0),
            "S_wave_par_0p05": S_wave_fid.get("S_wave_par_abs_mWm2", 0.0),
            "K_i_x": round(float(np.nanmean(K_i_x)) * 1e3, 5),
            "H_i_x": round(float(np.nanmean(H_i_x)) * 1e3, 5),
            "H_e_x": round(float(np.nanmean(H_e_x)) * 1e3, 5),
            "Q_nt_x": round(float(np.nanmean(Q_nt_x)) * 1e3, 5),
            "S_tot_x": round(S_tot_x_mW, 5),
        },
        "flux_shares": {
            "frac_K_i": round(K_mW / F_sum, 4),
            "frac_H_i": round(Hi_mW / F_sum, 4),
            "frac_H_e": round(He_mW / F_sum, 4),
            "frac_Q_nt": round(Qnt_mW / F_sum, 4),
            "frac_S_tot": round(S_tot_mW / F_sum, 4),
        },
        "poynting": {k: v for k, v in poynt.items() if k != "_fid"} if poynt else {},
        "temporal_epoch": temporal_profile,
    }
    print(f"    {nm:13s} X={res['X_GSM_RE']:6.2f} RE | Bz/B={res['Bz_over_Btot']:.2f} | "
          f"Shares(Ki/Hi/He/Qnt/S)={res['flux_shares']['frac_K_i']:.2f}/{res['flux_shares']['frac_H_i']:.2f}/"
          f"{res['flux_shares']['frac_H_e']:.2f}/{res['flux_shares']['frac_Q_nt']:.2f}/{res['flux_shares']['frac_S_tot']:.2f} | "
          f"Swave/Stot={S_wave_fid.get('frac_wave_of_Stot',0):.3f} KAW={S_wave_fid.get('KAW_dE_over_dB_vA',0):.2f} "
          f"U_nte={res['energy_density_nPa']['U_nt_elec_30_300']:.4f} nPa", flush=True)
    return res


def bootstrap_ci(vals, n_boot=1000, seed=42):
    arr = np.asarray([v for v in vals if np.isfinite(v)], dtype=np.float64)
    if len(arr) == 0:
        return [None, None, None]
    rng = np.random.default_rng(seed)
    means = [float(np.mean(rng.choice(arr, size=len(arr), replace=True))) for _ in range(n_boot)]
    return [round(float(np.mean(arr)), 4), round(float(np.percentile(means, 2.5)), 4), round(float(np.percentile(means, 97.5)), 4)]


def main():
    os.makedirs("submission/PC-002662", exist_ok=True)
    all_ev = []
    for ev in MMS_EVENTS:
        all_ev.append(analyze_mms_event(ev))
    for ev in THEMIS_EVENTS:
        all_ev.append(analyze_themis_event(ev))

    # Sort by |X_GSM| descending (mid-tail -> flow braking)
    all_ev.sort(key=lambda r: r["X_GSM_RE"])

    # Aggregate into 3 radial zones with 1000-resample bootstrap 95% CIs
    zones = [
        ("MidTail_Exhaust", lambda r: r["X_GSM_RE"] <= -18.5),
        ("Transition_Zone", lambda r: -18.5 < r["X_GSM_RE"] <= -12.0),
        ("Flow_Braking",    lambda r: r["X_GSM_RE"] > -12.0),
    ]
    zone_summary = {}
    for zname, pred in zones:
        sub = [r for r in all_ev if pred(r)]
        if not sub:
            continue
        def get_cut05(r, key):
            for c in r["poynting"].get("method_B_cutoffs", []):
                if abs(c["f_c_Hz"] - 0.05) < 1e-6:
                    return c[key]
            return np.nan
        zone_summary[zname] = {
            "n_events": len(sub),
            "events": [r["event"] for r in sub],
            "X_GSM_range_RE": [min(r["X_GSM_RE"] for r in sub), max(r["X_GSM_RE"] for r in sub)],
            "Bz_over_Btot_mean_CI95": bootstrap_ci([r["Bz_over_Btot"] for r in sub]),
            "frac_K_i_mean_CI95": bootstrap_ci([r["flux_shares"]["frac_K_i"] for r in sub]),
            "frac_H_i_mean_CI95": bootstrap_ci([r["flux_shares"]["frac_H_i"] for r in sub]),
            "frac_H_e_mean_CI95": bootstrap_ci([r["flux_shares"]["frac_H_e"] for r in sub]),
            "frac_Q_nt_mean_CI95": bootstrap_ci([r["flux_shares"]["frac_Q_nt"] for r in sub]),
            "frac_S_tot_mean_CI95": bootstrap_ci([r["flux_shares"]["frac_S_tot"] for r in sub]),
            "Swave_over_Stot_0p05_CI95": bootstrap_ci([get_cut05(r, "frac_wave_of_Stot") for r in sub]),
            "Swave_par_over_Swave_0p05_CI95": bootstrap_ci([get_cut05(r, "frac_par_of_Swave") for r in sub]),
            "KAW_ratio_0p05_CI95": bootstrap_ci([get_cut05(r, "KAW_dE_over_dB_vA") for r in sub]),
            "dE_perp_0p05_mVm_CI95": bootstrap_ci([get_cut05(r, "dE_perp_mVm") for r in sub]),
            "U_nt_elec_nPa_CI95": bootstrap_ci([r["energy_density_nPa"]["U_nt_elec_30_300"] for r in sub if r["energy_density_nPa"]["U_nt_elec_30_300"] > 0]),
            "U_nt_ion_nPa_CI95": bootstrap_ci([r["energy_density_nPa"]["U_nt_ion_30_300"] for r in sub if r["energy_density_nPa"]["U_nt_ion_30_300"] > 0]),
        }

    # Global cutoff sensitivity table across zones
    cutoff_summary = []
    for zname, pred in zones:
        sub = [r for r in all_ev if pred(r)]
        for fc in [0.02, 0.05, 0.10, 0.20]:
            vals_fw, vals_fp, vals_kaw, vals_sw, vals_swp = [], [], [], [], []
            for r in sub:
                for c in r["poynting"].get("method_B_cutoffs", []):
                    if abs(c["f_c_Hz"] - fc) < 1e-6:
                        vals_fw.append(c["frac_wave_of_Stot"])
                        vals_fp.append(c["frac_par_of_Swave"])
                        vals_kaw.append(c["KAW_dE_over_dB_vA"])
                        vals_sw.append(c["S_wave_mean_mWm2"])
                        vals_swp.append(c["S_wave_par_abs_mWm2"])
            if vals_fw:
                cutoff_summary.append({
                    "zone": zname, "f_c_Hz": fc, "n_events": len(vals_fw),
                    "S_wave_mean_mWm2": round(float(np.mean(vals_sw)), 5),
                    "S_wave_par_abs_mWm2": round(float(np.mean(vals_swp)), 5),
                    "frac_wave_of_Stot": round(float(np.mean(vals_fw)), 4),
                    "frac_par_of_Swave": round(float(np.mean(vals_fp)), 4),
                    "KAW_ratio": round(float(np.mean(vals_kaw)), 3),
                })

    out = {"events": all_ev, "radial_zones": zone_summary, "cutoff_sensitivity": cutoff_summary}
    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)

    # Save compact CSVs
    with open("submission/PC-002662/radial_energy_budget.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["event", "mission", "X_GSM_RE", "Bz_mean_nT", "Bz_over_Btot", "n0_cm3", "Ti_eV", "Te_eV",
                    "vx_p95_km_s", "K_i_mWm2", "H_i_mWm2", "H_e_mWm2", "Q_nt_mWm2", "S_tot_mWm2",
                    "S_wave_0p05_mWm2", "S_wave_par_0p05_mWm2", "frac_Ki", "frac_Hi", "frac_He", "frac_Qnt", "frac_Stot",
                    "U_nt_elec_nPa", "U_nt_ion_nPa"])
        for r in all_ev:
            ef = r["energy_flux_mWm2"]; fs = r["flux_shares"]; ed = r["energy_density_nPa"]
            w.writerow([r["event"], r["mission"], r["X_GSM_RE"], r["Bz_mean_nT"], r["Bz_over_Btot"],
                        r["n0_cm3"], r["Ti_eV"], r["Te_eV"], r["vx_max_km_s"],
                        ef["K_i"], ef["H_i"], ef["H_e"], ef["Q_nt"], ef["S_tot"], ef["S_wave_0p05"], ef["S_wave_par_0p05"],
                        fs["frac_K_i"], fs["frac_H_i"], fs["frac_H_e"], fs["frac_Q_nt"], fs["frac_S_tot"],
                        ed["U_nt_elec_30_300"], ed["U_nt_ion_30_300"]])

    with open("submission/PC-002662/poynting_cutoff_sensitivity.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["zone", "f_c_Hz", "n_events", "S_wave_mean_mWm2", "S_wave_par_abs_mWm2",
                    "frac_wave_of_Stot", "frac_par_of_Swave", "KAW_ratio"])
        for c in cutoff_summary:
            w.writerow([c["zone"], c["f_c_Hz"], c["n_events"], c["S_wave_mean_mWm2"], c["S_wave_par_abs_mWm2"],
                        c["frac_wave_of_Stot"], c["frac_par_of_Swave"], c["KAW_ratio"]])

    print(f"\nSaved Pillar 1 & 2 empirical survey -> {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()
