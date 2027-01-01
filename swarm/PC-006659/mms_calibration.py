#!/usr/bin/env python3
"""
Empirical MMS 4-spacecraft burst-mode calibration for PC-006659.
Fetches live MMS burst data via NASA CDAWeb REST API (cached in ./.tmp/PC-006659/mms/)
for 3 canonical turbulent magnetotail reconnection intervals (Ergun+ 2018/2020/2025;
Yanwen Wang, Swisdak, Drake+ Dec 2026 arXiv:2612.23531):
  - Event 1: 2017-07-26 07:26:15 - 07:31:00 UTC (high-rate 90s E/SCM: 07:27:30 - 07:29:00)
  - Event 2: 2017-08-01 11:23:15 - 11:27:45 UTC (high-rate 45s E/SCM: 11:24:30 - 11:25:15)
  - Event 3: 2019-08-31 11:54:50 - 11:59:10 UTC (high-rate 45s E/SCM: 11:56:00 - 11:56:45)

Computes:
  1. Mean/median/rms plasma parameters (B0, n, Ti, Te, beta_i, beta_e, vA, d_i, rho_i, rho_e, f_ci, f_lh, f_ce).
  2. Exact 4-spacecraft tetrahedron curlometer grad(B), curvature kappa = (b.grad)b,
     R_c = 1/|kappa|, and Buchner-Zelenyi adiabaticity parameters kappa_{B,i}, kappa_{B,e}.
  3. Broadband Welch PSDs of E_perp, E_par, B across 4 frequency bands:
       Band I   (MHD):                f < f_ci
       Band II  (Ion-kinetic / Hall): f_ci <= f < f_lh
       Band III (LH / Whistler):      f_lh <= f < f_ce
       Band IV  (Electron-kinetic):   f >= f_ce
     plus spectral slopes and dimensionless non-adiabatic kick parameters eps_E = dE_perp/(v_th B).
  4. Empirical bulk kinetic vs ion/electron thermal energy density partition vs local |B|/B0 and |v_ix|/vA.

Outputs: submission/PC-006659/mms_calibration.json
"""
import csv
import datetime as dt
import io
import json
import os
import urllib.request
import numpy as np
from scipy import signal

# Physical constants (SI)
E_CHARGE = 1.602176634e-19
M_P = 1.67262192369e-27
M_E = 9.1093837015e-31
MU_0 = 4.0 * np.pi * 1e-7
EPS_0 = 8.8541878128e-12

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
CACHE_DIR = os.environ.get("MMS_CACHE_DIR", "./.tmp/PC-006659/mms")
OUT_JSON = os.path.join(SCRIPT_DIR, "mms_calibration.json")

EVENTS = [
    {
        "name": "2017-07-26",
        "t0": "20170726T072615Z",
        "t1": "20170726T073100Z",
        "hf_t0": "20170726T072730Z",
        "hf_t1": "20170726T072900Z",
    },
    {
        "name": "2017-08-01",
        "t0": "20170801T112315Z",
        "t1": "20170801T112745Z",
        "hf_t0": "20170801T112430Z",
        "hf_t1": "20170801T112515Z",
    },
    {
        "name": "2019-08-31",
        "t0": "20190831T115450Z",
        "t1": "20190831T115910Z",
        "hf_t0": "20190831T115600Z",
        "hf_t1": "20190831T115645Z",
    },
]


def fetch_cdaweb_csv(dataset, t0, t1, variables, tag):
    os.makedirs(CACHE_DIR, exist_ok=True)
    cache_path = os.path.join(CACHE_DIR, f"{tag}.csv")
    if os.path.exists(cache_path) and os.path.getsize(cache_path) > 100:
        return cache_path
    var_str = ",".join(variables)
    url = f"https://cdaweb.gsfc.nasa.gov/WS/cdasr/1/dataviews/sp_phys/datasets/{dataset}/data/{t0},{t1}/{var_str}?format=csv"
    req = urllib.request.Request(url, headers={"Accept": "application/json", "User-Agent": "Mozilla/5.0"})
    meta = json.loads(urllib.request.urlopen(req, timeout=60).read().decode())
    if "FileDescription" not in meta or not meta["FileDescription"]:
        raise RuntimeError(f"CDAWeb returned no files for {dataset} {t0}-{t1}: {meta}")
    csv_url = meta["FileDescription"][0]["Name"]
    data = urllib.request.urlopen(urllib.request.Request(csv_url, headers={"User-Agent": "Mozilla/5.0"}), timeout=120).read()
    with open(cache_path, "wb") as f:
        f.write(data)
    return cache_path


def parse_cdaweb_csv(path):
    """Fast header-aware parser for CDAWeb CSV files returning (t_sec_epoch, col_names, data_float_array)."""
    times = []
    rows = []
    header = None
    minute_cache = {}
    with open(path, "r") as f:
        for line in f:
            if not line or line.startswith("#"):
                continue
            parts = line.strip().split(",")
            if header is None:
                header = parts[1:]
                continue
            ts = parts[0]
            try:
                if ts.endswith("Z"):
                    ts = ts[:-1]
                key = ts[:16]  # YYYY-MM-DDTHH:MM
                base = minute_cache.get(key)
                if base is None:
                    Y, M, D = int(key[0:4]), int(key[5:7]), int(key[8:10])
                    hh, mm = int(key[11:13]), int(key[14:16])
                    base = dt.datetime(Y, M, D, hh, mm, 0, tzinfo=dt.timezone.utc).timestamp()
                    minute_cache[key] = base
                ss = float(ts[17:])
                vals = [float(x) for x in parts[1:]]
            except Exception:
                continue
            times.append(base + ss)
            rows.append(vals)
    t = np.asarray(times, dtype=np.float64)
    arr = np.asarray(rows, dtype=np.float64)
    # Clean CDAWeb fill values (|x| > 1e18)
    arr[np.abs(arr) > 1e18] = np.nan
    return t, header, arr


def find_col(header, substrings):
    for sub in substrings:
        for i, h in enumerate(header):
            if sub.lower() in h.lower():
                return i
    raise KeyError(f"Could not find {substrings} in header {header}")


def interp_vec(t_target, t_src, vec_src):
    out = np.empty((len(t_target), vec_src.shape[1]), dtype=np.float64)
    for j in range(vec_src.shape[1]):
        mask = np.isfinite(vec_src[:, j])
        if np.sum(mask) < 2:
            out[:, j] = np.nan
        else:
            out[:, j] = np.interp(t_target, t_src[mask], vec_src[mask, j])
    return out


def compute_4sc_curlometer(t_ref, B_list, R_list):
    """
    Exact linear reciprocal-vector 4-spacecraft gradient tensor grad(B),
    curl(B), div(B), and magnetic field-line curvature kappa = (b.grad)b.
    B_list: list of 4 arrays (N, 3) in Tesla.
    R_list: list of 4 arrays (N, 3) in meters.
    Returns: B_mean (N,3), kappa_mag (N,) [1/m], divB_over_curlB (N,), L_tet_km (float).
    """
    N = len(t_ref)
    B_arr = np.stack(B_list, axis=1)  # (N, 4, 3)
    R_arr = np.stack(R_list, axis=1)  # (N, 4, 3)
    B_mean = np.mean(B_arr, axis=1)   # (N, 3)
    R_mean = np.mean(R_arr, axis=1, keepdims=True)
    dR = R_arr - R_mean               # (N, 4, 3)
    # Compute reciprocal vectors k_a = (dR_b x dR_c) / V_tet for cyclic permutations, or via pseudoinverse
    # Using exact normal equation: R_mat = sum_a dR_a outer dR_a (N,3,3), k_a = R_mat^{-1} dR_a
    # Check volumetric tensor
    R_mat = np.einsum("nai,naj->nij", dR, dR)  # (N, 3, 3)
    # Invert (N, 3, 3)
    R_inv = np.linalg.inv(R_mat)               # (N, 3, 3)
    # k_a[n, a, i] = sum_j R_inv[n, i, j] dR[n, a, j]
    k_vec = np.einsum("nij,naj->nai", R_inv, dR)  # (N, 4, 3)
    # Verify sum_a k_a = 0 and sum_a k_a dR_a^T = I
    # gradB[n, i, j] = d B_j / d x_i = sum_a k_a[n,a,i] * B_arr[n,a,j]
    gradB = np.einsum("nai,naj->nij", k_vec, B_arr)  # (N, 3, 3), index [i, j] = d_i B_j
    divB = gradB[:, 0, 0] + gradB[:, 1, 1] + gradB[:, 2, 2]
    curlB = np.stack([
        gradB[:, 1, 2] - gradB[:, 2, 1],
        gradB[:, 2, 0] - gradB[:, 0, 2],
        gradB[:, 0, 1] - gradB[:, 1, 0],
    ], axis=1)
    curlB_mag = np.linalg.norm(curlB, axis=1)
    div_ratio = np.abs(divB) / np.maximum(curlB_mag, 1e-30)

    # Curvature kappa = (b.grad)b = (b.grad B)/|B| - b * [b.(b.grad B)]/|B|
    Bmag = np.linalg.norm(B_mean, axis=1)
    b = B_mean / np.maximum(Bmag[:, None], 1e-30)
    # (b.grad)B_j = sum_i b_i * gradB[i, j]
    b_gradB = np.einsum("ni,nij->nj", b, gradB)
    b_dot = np.sum(b * b_gradB, axis=1, keepdims=True)
    kappa = (b_gradB - b * b_dot) / np.maximum(Bmag[:, None], 1e-30)
    kappa_mag = np.linalg.norm(kappa, axis=1)

    # Average spacecraft separation in km
    dists = []
    for a in range(4):
        for c in range(a + 1, 4):
            dists.append(np.median(np.linalg.norm(R_arr[:, a, :] - R_arr[:, c, :], axis=1)) / 1e3)
    return B_mean, kappa_mag, div_ratio, float(np.mean(dists))


def fit_power_law(f, psd, fmin, fmax):
    m = (f >= fmin) & (f <= fmax) & np.isfinite(psd) & (psd > 0)
    if np.sum(m) < 5:
        return float("nan")
    slope, _ = np.polyfit(np.log10(f[m]), np.log10(psd[m]), 1)
    return float(-slope)  # positive spectral index gamma where P ~ f^{-gamma}


def band_rms(f, psd, fmin, fmax):
    m = (f >= fmin) & (f < fmax) & np.isfinite(psd) & (psd >= 0)
    if np.sum(m) < 2:
        return 0.0
    return float(np.sqrt(np.trapezoid(psd[m], f[m])))


def analyze_event(ev):
    name = ev["name"]
    print(f"\n=== Analyzing MMS Event {name} ===", flush=True)
    # 1. Fetch 4-SC FGM B_gse and MEC/FGM R_gse separately (different cadences!)
    fgm_t, fgm_B, fgm_rt, fgm_R = [], [], [], []
    for sc in [1, 2, 3, 4]:
        ds = f"MMS{sc}_FGM_BRST_L2"
        vB = f"mms{sc}_fgm_b_gse_brst_l2"
        vR = f"mms{sc}_fgm_r_gse_brst_l2"
        pB = fetch_cdaweb_csv(ds, ev["t0"], ev["t1"], [vB], f"{name}_mms{sc}_fgm")
        tB, hdrB, arrB = parse_cdaweb_csv(pB)
        ix = find_col(hdrB, ["BX_GSE"])
        iy = find_col(hdrB, ["BY_GSE"])
        iz = find_col(hdrB, ["BZ_GSE"])
        fgm_t.append(tB)
        fgm_B.append(arrB[:, [ix, iy, iz]] * 1e-9)  # Tesla

        pR = fetch_cdaweb_csv(f"MMS{sc}_MEC_SRVY_L2_EPHTS04D", ev["t0"], ev["t1"], [f"mms{sc}_mec_r_gse"], f"{name}_mms{sc}_mec")
        tR, hdrR, arrR = parse_cdaweb_csv(pR)
        rx = find_col(hdrR, ["X_GSE", "RX", "x"])
        fgm_rt.append(tR)
        fgm_R.append(arrR[:, rx:rx+3] * 1e3)        # meters

    # 2. Fetch MMS1 FPI DIS-MOMS and DES-MOMS
    p_dis = fetch_cdaweb_csv(
        "MMS1_FPI_BRST_L2_DIS-MOMS", ev["t0"], ev["t1"],
        ["mms1_dis_numberdensity_brst", "mms1_dis_bulkv_gse_brst", "mms1_dis_temppara_brst", "mms1_dis_tempperp_brst"],
        f"{name}_mms1_dis"
    )
    t_i, hdr_i, arr_i = parse_cdaweb_csv(p_dis)
    n_i = arr_i[:, find_col(hdr_i, ["N_cm"])] * 1e6
    vx_i = find_col(hdr_i, ["VX_GSE"])
    v_i = arr_i[:, vx_i:vx_i+3] * 1e3
    Ti_par = arr_i[:, find_col(hdr_i, ["PARA"])]
    Ti_perp = arr_i[:, find_col(hdr_i, ["PERP"])]
    Ti_eV = (Ti_par + 2.0 * Ti_perp) / 3.0

    p_des = fetch_cdaweb_csv(
        "MMS1_FPI_BRST_L2_DES-MOMS", ev["t0"], ev["t1"],
        ["mms1_des_numberdensity_brst", "mms1_des_bulkv_gse_brst", "mms1_des_temppara_brst", "mms1_des_tempperp_brst"],
        f"{name}_mms1_des"
    )
    t_e, hdr_e, arr_e = parse_cdaweb_csv(p_des)
    n_e = arr_e[:, find_col(hdr_e, ["N_cm"])] * 1e6
    vx_e = find_col(hdr_e, ["VX_GSE"])
    v_e = arr_e[:, vx_e:vx_e+3] * 1e3
    Te_par = arr_e[:, find_col(hdr_e, ["PARA"])]
    Te_perp = arr_e[:, find_col(hdr_e, ["PERP"])]
    Te_eV = (Te_par + 2.0 * Te_perp) / 3.0

    # 3. Fetch high-rate 8192 Hz EDP_DCE and SCM_SCB on hf window (use 45s window for fast crisp spectra)
    p_edp = fetch_cdaweb_csv(
        "MMS1_EDP_BRST_L2_DCE", ev["hf_t0"], ev["hf_t1"],
        ["mms1_edp_dce_gse_brst_l2"],
        f"{name}_mms1_edp"
    )
    t_E, hdr_E, arr_E = parse_cdaweb_csv(p_edp)
    ex_c = find_col(hdr_E, ["EX_GSE"])
    E_gse = arr_E[:, ex_c:ex_c+3] * 1e-3         # V/m

    p_scm = fetch_cdaweb_csv(
        "MMS1_SCM_BRST_L2_SCB", ev["hf_t0"], ev["hf_t1"],
        ["mms1_scm_acb_gse_scb_brst_l2"],
        f"{name}_mms1_scm"
    )
    t_S, hdr_S, arr_S = parse_cdaweb_csv(p_scm)
    bx_s = find_col(hdr_S, ["BX", "X_GSE", "B_GSE"])
    B_scm = arr_S[:, bx_s:bx_s+3] * 1e-9         # Tesla

    # Clean physical magnetotail bounds (removes rare CDAWeb fill/range flags)
    for sc in range(4):
        bm = np.linalg.norm(fgm_B[sc], axis=1)
        fgm_B[sc][bm > 200e-9] = np.nan
    n_i[(n_i <= 0) | (n_i > 50e6)] = np.nan
    n_e[(n_e <= 0) | (n_e > 50e6)] = np.nan
    Ti_eV[(Ti_eV <= 0) | (Ti_eV > 1e5)] = np.nan
    Te_eV[(Te_eV <= 0) | (Te_eV > 1e5)] = np.nan
    E_gse[np.linalg.norm(E_gse, axis=1) > 0.5] = np.nan

    # Align 4-SC FGM onto strict common 4-spacecraft FGM & MEC overlap (zero boundary clamping!)
    t_start_common = max([fgm_t[s][0] for s in range(4)] + [fgm_rt[s][0] for s in range(4)])
    t_end_common = min([fgm_t[s][-1] for s in range(4)] + [fgm_rt[s][-1] for s in range(4)])
    t_ref = fgm_t[0][::2]
    t_ref = t_ref[(t_ref >= t_start_common) & (t_ref <= t_end_common)]
    B4 = [interp_vec(t_ref, fgm_t[s], fgm_B[s]) for s in range(4)]
    R4 = [interp_vec(t_ref, fgm_rt[s], fgm_R[s]) for s in range(4)]
    valid = np.all(np.isfinite(B4[0]), axis=1) & np.all(np.isfinite(R4[0]), axis=1)
    for s in range(1, 4):
        valid &= np.all(np.isfinite(B4[s]), axis=1) & np.all(np.isfinite(R4[s]), axis=1)
    t_ref = t_ref[valid]
    B4 = [b[valid] for b in B4]
    R4 = [r[valid] for r in R4]
    B_mean, kappa_mag, div_ratio, L_tet_km = compute_4sc_curlometer(t_ref, B4, R4)
    B_mag = np.linalg.norm(B_mean, axis=1)
    B0_rms = float(np.sqrt(np.mean(B_mag ** 2)))
    B_med = float(np.median(B_mag))
    B_vec_mean = np.mean(B_mean, axis=0)
    dB_rms = float(np.sqrt(np.mean(np.sum((B_mean - B_vec_mean) ** 2, axis=1))))
    dB_over_Bmed = dB_rms / max(B_med, 1e-12)

    # Interpolate plasma moments onto t_ref
    ni_r = np.interp(t_ref, t_i[np.isfinite(n_i)], n_i[np.isfinite(n_i)])
    Ti_r = np.interp(t_ref, t_i[np.isfinite(Ti_eV)], Ti_eV[np.isfinite(Ti_eV)])
    Te_r = np.interp(t_ref, t_e[np.isfinite(Te_eV)], Te_eV[np.isfinite(Te_eV)])
    ne_r = np.interp(t_ref, t_e[np.isfinite(n_e)], n_e[np.isfinite(n_e)])
    vi_r = interp_vec(t_ref, t_i, v_i)

    # Characteristic scales (using median n, Ti, Te and B0_rms as asymptotic lobe/characteristic field)
    n0 = float(np.median(ne_r))
    Ti0 = float(np.median(Ti_r))
    Te0 = float(np.median(Te_r))
    vA = B0_rms / np.sqrt(MU_0 * n0 * M_P)
    vthi = np.sqrt(2.0 * Ti0 * E_CHARGE / M_P)
    vthe = np.sqrt(2.0 * Te0 * E_CHARGE / M_E)
    f_ci = E_CHARGE * B0_rms / (2.0 * np.pi * M_P)
    f_ce = E_CHARGE * B0_rms / (2.0 * np.pi * M_E)
    f_lh = np.sqrt(f_ci * f_ce)
    f_ci_med = E_CHARGE * B_med / (2.0 * np.pi * M_P)
    f_ce_med = E_CHARGE * B_med / (2.0 * np.pi * M_E)
    d_i = np.sqrt(M_P / (MU_0 * n0 * E_CHARGE ** 2))
    d_e = np.sqrt(M_E / (MU_0 * n0 * E_CHARGE ** 2))
    rho_i0 = vthi / (2.0 * np.pi * f_ci)
    rho_e0 = vthe / (2.0 * np.pi * f_ce)
    beta_i = (n0 * Ti0 * E_CHARGE) / (B0_rms ** 2 / (2.0 * MU_0))
    beta_e = (n0 * Te0 * E_CHARGE) / (B0_rms ** 2 / (2.0 * MU_0))

    # Instantaneous gyroradii and Buchner-Zelenyi kappa_B = sqrt(R_c / rho_s)
    # Use thermal speed sqrt(2 T_perp / m) with local |B|
    rho_i_loc = np.sqrt(2.0 * np.maximum(Ti_r, 1.0) * E_CHARGE / M_P) * M_P / (E_CHARGE * np.maximum(B_mag, 1e-11))
    rho_e_loc = np.sqrt(2.0 * np.maximum(Te_r, 1.0) * E_CHARGE / M_E) * M_E / (E_CHARGE * np.maximum(B_mag, 1e-11))
    R_c = 1.0 / np.maximum(kappa_mag, 1e-12)
    kappa_Bi = np.sqrt(R_c / np.maximum(rho_i_loc, 1.0))
    kappa_Be = np.sqrt(R_c / np.maximum(rho_e_loc, 1.0))

    # Filter well-resolved curlometer points (divB/curlB < 0.5) as a robustness check alongside all points
    qmask = (div_ratio < 0.5) & np.isfinite(kappa_Bi) & np.isfinite(kappa_Be)

    # High-rate E_perp, E_par and plasma-frame E'_perp = (E + v_i x B)_perp spectra from EDP_DCE (8192 Hz)
    mE = np.all(np.isfinite(E_gse), axis=1)
    t_E = t_E[mE]
    E_gse = E_gse[mE]
    fs_E = float(1.0 / np.median(np.diff(t_E)))
    # Interpolate MMS1 FGM and FPI ion velocity onto t_E to get local b_hat and E' = E + v_i x B
    B1_at_E = interp_vec(t_E, fgm_t[0], fgm_B[0])
    Vi_at_E = interp_vec(t_E, t_i, v_i)
    B1_mag_E = np.linalg.norm(B1_at_E, axis=1, keepdims=True)
    b_at_E = B1_at_E / np.maximum(B1_mag_E, 1e-12)
    E_par = np.sum(E_gse * b_at_E, axis=1)
    E_perp_vec = E_gse - E_par[:, None] * b_at_E
    Ep_gse = E_gse + np.cross(Vi_at_E, B1_at_E)
    Ep_perp_vec = Ep_gse - np.sum(Ep_gse * b_at_E, axis=1, keepdims=True) * b_at_E
    # Use full-window Hann periodogram for low-freq Band I (< 2 Hz) and Welch for >= 2 Hz
    fE_lo, P_Epar_lo = signal.periodogram(E_par, fs=fs_E, window="hann")
    P_Eperp_lo = np.zeros_like(P_Epar_lo)
    P_Epperp_lo = np.zeros_like(P_Epar_lo)
    for j in range(3):
        _, Pj = signal.periodogram(E_perp_vec[:, j], fs=fs_E, window="hann")
        P_Eperp_lo += Pj
        _, Pjp = signal.periodogram(Ep_perp_vec[:, j], fs=fs_E, window="hann")
        P_Epperp_lo += Pjp
    nperseg_E = min(len(t_E) // 4, 65536)
    fE, P_Epar = signal.welch(E_par, fs=fs_E, nperseg=nperseg_E)
    P_Eperp = np.zeros_like(P_Epar)
    P_Epperp = np.zeros_like(P_Epar)
    for j in range(3):
        _, Pj = signal.welch(E_perp_vec[:, j], fs=fs_E, nperseg=nperseg_E)
        P_Eperp += Pj
        _, Pjp = signal.welch(Ep_perp_vec[:, j], fs=fs_E, nperseg=nperseg_E)
        P_Epperp += Pjp

    # FGM PSD (low freq: 0.02 - 10 Hz) + SCM PSD (high freq: 4 - 4000 Hz)
    fs_B = float(1.0 / np.median(np.diff(t_ref)))
    nperseg_B = min(len(t_ref) // 4, 4096)
    fB_lo, PB_lo = signal.welch(B_mean[:, 0], fs=fs_B, nperseg=nperseg_B)
    for j in [1, 2]:
        _, Pj = signal.welch(B_mean[:, j], fs=fs_B, nperseg=nperseg_B)
        PB_lo += Pj

    mS = np.all(np.isfinite(B_scm), axis=1)
    t_S = t_S[mS]
    B_scm = B_scm[mS]
    fs_S = float(1.0 / np.median(np.diff(t_S)))
    nperseg_S = min(len(t_S) // 4, 65536)
    fB_hi, PB_hi = signal.welch(B_scm[:, 0], fs=fs_S, nperseg=nperseg_S)
    for j in [1, 2]:
        _, Pj = signal.welch(B_scm[:, j], fs=fs_S, nperseg=nperseg_S)
        PB_hi += Pj

    # Band boundaries based on B0_rms gyrofrequencies
    bands = [
        ("Band_I_MHD", 0.03, f_ci),
        ("Band_II_IonKinetic", f_ci, f_lh),
        ("Band_III_LH_Whistler", f_lh, f_ce),
        ("Band_IV_ElectronKinetic", f_ce, min(3500.0, 0.45 * fs_E)),
    ]
    band_stats = {}
    for bname, fl, fh in bands:
        if fh <= 2.0:
            dE_perp = band_rms(fE_lo, P_Eperp_lo, fl, fh)
            dEp_perp = band_rms(fE_lo, P_Epperp_lo, fl, fh)
            dE_par = band_rms(fE_lo, P_Epar_lo, fl, fh)
        elif fl < 2.0:
            dE_perp = float(np.hypot(band_rms(fE_lo, P_Eperp_lo, fl, 2.0), band_rms(fE, P_Eperp, 2.0, fh)))
            dEp_perp = float(np.hypot(band_rms(fE_lo, P_Epperp_lo, fl, 2.0), band_rms(fE, P_Epperp, 2.0, fh)))
            dE_par = float(np.hypot(band_rms(fE_lo, P_Epar_lo, fl, 2.0), band_rms(fE, P_Epar, 2.0, fh)))
        else:
            dE_perp = band_rms(fE, P_Eperp, fl, fh)
            dEp_perp = band_rms(fE, P_Epperp, fl, fh)
            dE_par = band_rms(fE, P_Epar, fl, fh)
        # Use FGM below 5 Hz and SCM above 5 Hz
        dB_sq = 0.0
        if fl < 5.0:
            dB_sq += band_rms(fB_lo, PB_lo, fl, min(fh, 5.0)) ** 2
        if fh > 5.0:
            dB_sq += band_rms(fB_hi, PB_hi, max(fl, 5.0), fh) ** 2
        dB = float(np.sqrt(dB_sq))
        band_stats[bname] = {
            "f_min_Hz": round(fl, 4),
            "f_max_Hz": round(fh, 4),
            "dE_perp_mV_m": round(dE_perp * 1e3, 4),
            "dEp_perp_mV_m": round(dEp_perp * 1e3, 4),
            "dE_par_mV_m": round(dE_par * 1e3, 4),
            "dB_nT": round(dB * 1e9, 4),
            "dE_perp_over_vAB0": round(dE_perp / max(vA * B0_rms, 1e-12), 4),
            "dEp_perp_over_vAB0": round(dEp_perp / max(vA * B0_rms, 1e-12), 4),
            "eps_E_ion": round(dE_perp / max(vthi * B_med, 1e-12), 4),
            "eps_E_electron": round(dE_perp / max(vthe * B_med, 1e-12), 5),
            "dE_over_dB_in_vA": round((dE_perp / max(dB, 1e-15)) / max(vA, 1.0), 3) if dB > 1e-13 else None,
        }

    # Spectral slopes
    slopes = {
        "gamma_Eperp_BandII": round(fit_power_law(fE, P_Eperp, max(f_ci, 0.2), f_lh), 3),
        "gamma_Eperp_BandIII": round(fit_power_law(fE, P_Eperp, f_lh, f_ce), 3),
        "gamma_Epar_BandIII": round(fit_power_law(fE, P_Epar, f_lh, f_ce), 3),
        "gamma_B_BandII": round(fit_power_law(fB_lo, PB_lo, max(f_ci, 0.2), min(f_lh, 8.0)), 3),
        "gamma_B_BandIII": round(fit_power_law(fB_hi, PB_hi, max(f_lh, 8.0), f_ce), 3),
    }

    # Empirical energy-density partition (J/m^3 -> nPa): bulk ion kinetic, thermal ion, thermal electron, magnetic
    vi_sq = np.sum(vi_r ** 2, axis=1)
    U_bulk = 0.5 * ni_r * M_P * vi_sq
    U_thi = 1.5 * ni_r * Ti_r * E_CHARGE
    U_the = 1.5 * ne_r * Te_r * E_CHARGE
    U_B = (B_mag ** 2) / (2.0 * MU_0)
    U_plasma = U_bulk + U_thi + U_the

    # Condition on local |B|/B0_rms (low-B current sheet vs high-B exhaust/lobe)
    lowB = B_mag < 0.5 * B0_rms
    highB = B_mag >= 0.8 * B0_rms
    def part_summary(mask):
        if np.sum(mask) < 10:
            return None
        ub = float(np.mean(U_bulk[mask]))
        ui = float(np.mean(U_thi[mask]))
        ue = float(np.mean(U_the[mask]))
        um = float(np.mean(U_B[mask]))
        up = ub + ui + ue
        return {
            "n_samples": int(np.sum(mask)),
            "U_bulk_nPa": round(ub * 1e9, 4),
            "U_thi_nPa": round(ui * 1e9, 4),
            "U_the_nPa": round(ue * 1e9, 4),
            "U_B_nPa": round(um * 1e9, 4),
            "frac_plasma_bulk": round(ub / max(up, 1e-30), 4),
            "frac_plasma_thi": round(ui / max(up, 1e-30), 4),
            "frac_plasma_the": round(ue / max(up, 1e-30), 4),
        }

    # Event summary dictionary
    res = {
        "event": name,
        "interval_utc": f"{ev['t0']}..{ev['t1']}",
        "hf_interval_utc": f"{ev['hf_t0']}..{ev['hf_t1']}",
        "n_fgm_samples": int(len(t_ref)),
        "tetrahedron_sep_km": round(L_tet_km, 2),
        "curlometer_frac_div_lt_0p5": round(float(np.mean(qmask)), 4),
        "plasma_params": {
            "B0_rms_nT": round(B0_rms * 1e9, 3),
            "B_med_nT": round(B_med * 1e9, 3),
            "B_p10_nT": round(float(np.percentile(B_mag, 10)) * 1e9, 3),
            "dB_over_Bmed": round(dB_over_Bmed, 3),
            "n0_cm3": round(n0 * 1e-6, 4),
            "Ti_eV": round(Ti0, 1),
            "Te_eV": round(Te0, 1),
            "Ti_over_Te": round(Ti0 / max(Te0, 1.0), 2),
            "beta_i": round(beta_i, 3),
            "beta_e": round(beta_e, 3),
            "vA_km_s": round(vA * 1e-3, 1),
            "vthi_km_s": round(vthi * 1e-3, 1),
            "vthe_km_s": round(vthe * 1e-3, 1),
            "d_i_km": round(d_i * 1e-3, 1),
            "d_e_km": round(d_e * 1e-3, 2),
            "rho_i0_km": round(rho_i0 * 1e-3, 1),
            "rho_e0_km": round(rho_e0 * 1e-3, 2),
            "f_ci_Hz": round(f_ci, 4),
            "f_lh_Hz": round(f_lh, 3),
            "f_ce_Hz": round(f_ce, 2),
            "f_ci_med_Hz": round(f_ci_med, 4),
            "f_ce_med_Hz": round(f_ce_med, 2),
        },
        "curvature_nonadiabaticity_all": {
            "kappa_Bi_p10_p50_p90": [round(float(np.percentile(kappa_Bi, p)), 3) for p in [10, 50, 90]],
            "kappa_Be_p10_p50_p90": [round(float(np.percentile(kappa_Be, p)), 3) for p in [10, 50, 90]],
            "frac_kappa_Bi_lt_1": round(float(np.mean(kappa_Bi < 1.0)), 4),
            "frac_kappa_Bi_lt_3": round(float(np.mean(kappa_Bi < 3.0)), 4),
            "frac_kappa_Be_lt_1": round(float(np.mean(kappa_Be < 1.0)), 4),
            "frac_kappa_Be_lt_3": round(float(np.mean(kappa_Be < 3.0)), 4),
        },
        "curvature_nonadiabaticity_div_lt_0p5": {
            "kappa_Bi_p10_p50_p90": [round(float(np.percentile(kappa_Bi[qmask], p)), 3) for p in [10, 50, 90]] if np.sum(qmask) > 10 else [],
            "kappa_Be_p10_p50_p90": [round(float(np.percentile(kappa_Be[qmask], p)), 3) for p in [10, 50, 90]] if np.sum(qmask) > 10 else [],
            "frac_kappa_Bi_lt_1": round(float(np.mean(kappa_Bi[qmask] < 1.0)), 4) if np.sum(qmask) > 10 else None,
            "frac_kappa_Bi_lt_3": round(float(np.mean(kappa_Bi[qmask] < 3.0)), 4) if np.sum(qmask) > 10 else None,
            "frac_kappa_Be_lt_1": round(float(np.mean(kappa_Be[qmask] < 1.0)), 4) if np.sum(qmask) > 10 else None,
            "frac_kappa_Be_lt_3": round(float(np.mean(kappa_Be[qmask] < 3.0)), 4) if np.sum(qmask) > 10 else None,
        },
        "spectral_slopes": slopes,
        "bands": band_stats,
        "energy_partition_empirical": {
            "all": part_summary(np.ones(len(t_ref), dtype=bool)),
            "low_B_lt_0p5B0": part_summary(lowB),
            "high_B_ge_0p8B0": part_summary(highB),
        },
    }
    print(f"  B0={res['plasma_params']['B0_rms_nT']} nT, Bmed={res['plasma_params']['B_med_nT']} nT, "
          f"n={res['plasma_params']['n0_cm3']} cm-3, Ti={Ti0:.0f} eV, Te={Te0:.0f} eV, beta_i={beta_i:.2f}")
    print(f"  f_ci={f_ci:.3f} Hz, f_lh={f_lh:.2f} Hz, f_ce={f_ce:.1f} Hz | tet={L_tet_km:.1f} km")
    print(f"  kappa_Bi<3: {res['curvature_nonadiabaticity_all']['frac_kappa_Bi_lt_3']*100:.1f}% "
          f"(<1: {res['curvature_nonadiabaticity_all']['frac_kappa_Bi_lt_1']*100:.1f}%) | "
          f"kappa_Be<3: {res['curvature_nonadiabaticity_all']['frac_kappa_Be_lt_3']*100:.1f}% "
          f"(<1: {res['curvature_nonadiabaticity_all']['frac_kappa_Be_lt_1']*100:.1f}%)")
    for bn, bs in band_stats.items():
        print(f"    {bn}: dE_perp={bs['dE_perp_mV_m']:.2f} mV/m, dE_par={bs['dE_par_mV_m']:.2f} mV/m, "
              f"dB={bs['dB_nT']:.3f} nT, dE_perp/(vA B0)={bs['dE_perp_over_vAB0']:.3f}")
    return res


def main():
    results = []
    for ev in EVENTS:
        results.append(analyze_event(ev))

    # Cross-event summary (median across the 3 events) to calibrate test-particle turbulence spectrum
    band_names = ["Band_I_MHD", "Band_II_IonKinetic", "Band_III_LH_Whistler", "Band_IV_ElectronKinetic"]
    median_bands = {}
    for bn in band_names:
        median_bands[bn] = {
            "median_dE_perp_over_vAB0": round(float(np.median([r["bands"][bn]["dE_perp_over_vAB0"] for r in results])), 4),
            "median_dEp_perp_over_vAB0": round(float(np.median([r["bands"][bn]["dEp_perp_over_vAB0"] for r in results])), 4),
            "median_dE_par_over_dE_perp": round(float(np.median([r["bands"][bn]["dE_par_mV_m"] / max(r["bands"][bn]["dE_perp_mV_m"], 1e-9) for r in results])), 4),
            "median_dB_over_B0": round(float(np.median([r["bands"][bn]["dB_nT"] / max(r["plasma_params"]["B0_rms_nT"], 1e-9) for r in results])), 5),
        }

    out = {
        "events": results,
        "cross_event_calibration": {
            "median_beta_i": round(float(np.median([r["plasma_params"]["beta_i"] for r in results])), 3),
            "median_beta_e": round(float(np.median([r["plasma_params"]["beta_e"] for r in results])), 3),
            "median_Ti_over_Te": round(float(np.median([r["plasma_params"]["Ti_over_Te"] for r in results])), 2),
            "median_dB_over_Bmed": round(float(np.median([r["plasma_params"]["dB_over_Bmed"] for r in results])), 3),
            "median_gamma_Eperp_BandII": round(float(np.nanmedian([r["spectral_slopes"]["gamma_Eperp_BandII"] for r in results])), 3),
            "median_gamma_Eperp_BandIII": round(float(np.nanmedian([r["spectral_slopes"]["gamma_Eperp_BandIII"] for r in results])), 3),
            "median_bands": median_bands,
        },
    }
    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved empirical MMS calibration -> {OUT_JSON}")


if __name__ == "__main__":
    main()
