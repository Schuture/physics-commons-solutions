#!/usr/bin/env python3
"""Pure-Python Starburst99 v7.0.1 WM-Basic + PoWR + Lejeune SSP synthesizer.

Directly reads the official STScI Starburst99 v7.0.1 evolutionary tracks and
atmosphere libraries from galaxy.tar.gz (Leitherer et al. 1999, 2010, 2014):
  - WM-Basic expanding-atmosphere non-LTE UV spectra (ifa_line/cont_*.txt, 900-2998 A,
    lambda/dlambda = 3860, dv = 77.6 km/s, Z = 0.05, 0.2, 0.4, 1.0, 2.0 Zsun)
  - PoWR Wolf-Rayet spectra (PoWR-WN/WC-Z*.txt)
  - Lejeune/Kurucz broadband atmospheres (lcb97_*.flu, 91-1.6e6 A)
  - Pauldrach WMbasic_OB & CMFGEN_WN/WC ionizing spectra for Q(H^0), Q(He^0), Q(He^+)

Follows Starburst99's galaxy.f isochrone-synthesis equations (EEP interpolation,
nearest-atmosphere matching with d^2 = (dlogTeff)^2 + 5*(dlogg)^2 for WM-Basic,
same WR Teff/Xsurf/C/N/O classification) and validates directly against STScI's
official standard.ifaspec and standard.quanta outputs.

Outputs compact SSP cube NPZs containing pure stellar UV spectra (line & cont),
optical spectra (from lcb97, for Balmer break & beta_UV), and ionizing rates Q(H^0).
"""
import argparse
import os
import re
import time
import numpy as np

# Physical constants (cgs)
H_PLANCK = 6.62607015e-27
C_ANG_S = 2.99792458e18
SIGMA_SB = 5.670374419e-5
LSUN = 3.828e33
RSUN = 6.957e10
PC_CM = 3.085677581e18

# Starburst99 continuum anchor wavelengths for Kurucz/Lejeune normalization (galaxy.f line 4990)
FREELAM1 = np.array([
    899.9, 1085., 1150., 1280., 1310., 1360., 1430., 1480.,
    1510., 1580., 1630., 1680., 1740., 1785., 1820., 1875.,
    2035., 2235., 2565., 2745., 2895., 2999.
])

# Track configurations: name -> (track_file, ifa_tag, lcb_tag, wr_ztag, xmwr, Z_val)
TRACK_CONFIGS = {
    "geneva_std_z001": ("modc001.dat", "m13", "m13", "Z001", 80.0, 0.001),
    "geneva_std_z004": ("modc004.dat", "m07", "m07", "Z004", 52.0, 0.004),
    "geneva_std_z008": ("modc008.dat", "m04", "m04", "Z008", 42.0, 0.008),
    "geneva_std_z020": ("modc020.dat", "p00", "p00", "Z020", 32.0, 0.020),
    "geneva_std_z040": ("modc040.dat", "p03", "p03", "Z040", 25.0, 0.040),
    "geneva_v00_z002": ("Z0020v00.txt", "m07", "m07", "Z004", 84.0, 0.002),
    "geneva_v40_z002": ("Z0020v40.txt", "m07", "m07", "Z004", 55.0, 0.002),
    "geneva_v00_z014": ("Z0140v00.txt", "p00", "p00", "Z020", 25.0, 0.014),
    "geneva_v40_z014": ("Z0140v40.txt", "p00", "p00", "Z020", 20.0, 0.014),
    # Match Z0020v40 with 0.05 Zsun WM-Basic (m13) to test low-Z wind strength at Z~0.05-0.14 Zsun
    "geneva_v40_z002_m13": ("Z0020v40.txt", "m13", "m13", "Z001", 55.0, 0.001),
    "geneva_v00_z002_m13": ("Z0020v00.txt", "m13", "m13", "Z001", 84.0, 0.001),
}

def read_ifa_wave(sb99_dir):
    return np.loadtxt(os.path.join(sb99_dir, "lejeune", "ifa_wave.txt")).ravel()

def read_ifa_grid(sb99_dir, tag, kind="line"):
    path = os.path.join(sb99_dir, "lejeune", f"ifa_{kind}_{tag}.txt")
    with open(path) as f:
        lines = [l.strip() for l in f if l.strip()]
    nmod = 86
    teff = np.zeros(nmod)
    logg = np.zeros(nmod)
    flux = np.zeros((nmod, 4200))
    idx = 0
    for j in range(nmod):
        parts = lines[idx].split()
        teff[j] = float(parts[0])
        logg[j] = float(parts[1])
        idx += 1
        vals = []
        for _ in range(600):
            s = lines[idx]
            # Fixed-width Fortran 7e11.3 format (negative numbers may lack separating spaces)
            row = [float(x) for x in re.findall(r"[+-]?\d+\.\d+[eE][+-]?\d+", s)]
            vals.extend(row)
            idx += 1
        flux[j] = np.array(vals[:4200])
    return teff, logg, flux

def read_lcb97(sb99_dir, tag):
    path = os.path.join(sb99_dir, "lejeune", f"lcb97_{tag}.flu")
    with open(path) as f:
        raw = f.read().split()
    wave = np.array([float(x) for x in raw[:1221]])
    pos = 1221
    teff, logg, flux = [], [], []
    while pos + 4 + 1221 <= len(raw):
        # id, teff, logg, [Fe/H]
        t = float(raw[pos + 1])
        g = float(raw[pos + 2])
        fl = np.array([float(x) for x in raw[pos + 4: pos + 4 + 1221]])
        teff.append(t)
        logg.append(g)
        flux.append(fl)
        pos += 4 + 1221
    return wave, np.array(teff), np.array(logg), np.array(flux)

def read_powr(sb99_dir, wr_type, ztag):
    """Read PoWR WN or WC grid (flux at 10 pc -> convert to surface flux)."""
    path = os.path.join(sb99_dir, "lejeune", f"PoWR-{wr_type}-{ztag}.txt")
    with open(path) as f:
        lines = f.read().splitlines()
    # Skip until line with CCCCC
    i = 0
    while i < len(lines) and "CCCC" not in lines[i]:
        i += 1
    i += 1
    models = []
    while i < len(lines):
        while i < len(lines) and not lines[i].strip():
            i += 1
        if i >= len(lines):
            break
        parts = lines[i].split()
        if len(parts) < 3:
            i += 1
            continue
        teff = float(parts[1])
        rad_rsun = float(parts[2])
        i += 1
        npts = int(lines[i].split()[0])
        i += 1
        w = np.zeros(npts)
        fl = np.zeros(npts)
        for k in range(npts):
            p = lines[i + k].split()
            w[k] = float(p[0])
            fl[k] = float(p[1])
        i += npts
        # Convert flux at 10 pc to stellar surface flux F_lambda (incl pi)
        scale = (10.0 * PC_CM) ** 2 / (rad_rsun * RSUN) ** 2
        models.append((teff, rad_rsun, w, fl * scale))
    return models

def read_wmbasic_ob_ion(sb99_dir, ztag):
    """Read Pauldrach WMbasic_OB ionizing spectra for Q(H^0) (flux is surface F_lambda)."""
    path = os.path.join(sb99_dir, "lejeune", f"WMbasic_OB_{ztag}.dat")
    with open(path) as f:
        lines = f.read().splitlines()
    i = 0
    while i < len(lines) and "CCCC" not in lines[i]:
        i += 1
    i += 1
    models = []
    while i < len(lines):
        while i < len(lines) and not lines[i].strip():
            i += 1
        if i >= len(lines):
            break
        parts = lines[i].split()
        if len(parts) == 4:
            # New model header: num, logTeff, logLum, logg
            try:
                logt, logl, logg = float(parts[1]), float(parts[2]), float(parts[3])
            except ValueError:
                i += 1
                continue
            i += 1
            w, fl = [], []
            while i < len(lines):
                s = lines[i].strip()
                if not s:
                    i += 1
                    continue
                ps = s.split()
                if len(ps) == 4:
                    break
                if len(ps) == 2:
                    w.append(float(ps[0]))
                    fl.append(float(ps[1]))
                i += 1
            w, fl = np.array(w), np.array(fl) * (4.0 * np.pi)  # Eddington flux H_lam -> 4*pi*H_lam (galaxy.f line 852)
            models.append((10.0 ** logt, logg, w, fl))
        else:
            i += 1
    return models

def read_track(sb99_dir, track_file):
    """Parse Geneva rotating (Z*.txt, 24 masses x 400 EEPs) or std (modc*.dat, 21-22 masses x 51 EEPs).
    Returns list of dicts sorted by ascending initial mass:
      mass, age (yr), mcurr, logL, logTeff, X, Y, C12, N14, O16
    """
    path = os.path.join(sb99_dir, "tracks", track_file)
    with open(path) as f:
        lines = f.read().splitlines()
    tracks = []
    i = 0
    while i < len(lines):
        line = lines[i].strip()
        m = re.match(r"^(\d+\.\d+)\s*(RO|NR|WR)?$", line)
        if m and float(m.group(1)) >= 0.5 and float(m.group(1)) <= 200.0:
            mini = float(m.group(1))
            i += 1
            rows = []
            while i < len(lines):
                s = lines[i].strip()
                if not s:
                    i += 1
                    if rows:
                        # blank line after block ends block? Check next non-blank
                        j = i
                        while j < len(lines) and not lines[j].strip():
                            j += 1
                        if j < len(lines) and re.match(r"^(\d+\.\d+)\s*(RO|NR|WR)?$", lines[j].strip()):
                            break
                    continue
                if re.match(r"^(\d+\.\d+)\s*(RO|NR|WR)?$", s):
                    break
                ps = s.split()
                if len(ps) >= 10:
                    try:
                        # EEP, age, mcurr, logL, logTeff, X, Y, C12, N14, O16, ...
                        rows.append([float(ps[k]) for k in range(1, 10)])
                    except ValueError:
                        pass
                i += 1
            if len(rows) >= 10:
                arr = np.array(rows)
                tracks.append({
                    "mass": mini,
                    "age": arr[:, 0],
                    "mcurr": arr[:, 1],
                    "logL": arr[:, 2],
                    "logTeff": arr[:, 3],
                    "X": arr[:, 4],
                    "Y": arr[:, 5],
                    "C12": arr[:, 6],
                    "N14": arr[:, 7],
                    "O16": arr[:, 8],
                })
        else:
            i += 1
    tracks.sort(key=lambda d: d["mass"])
    return tracks

def kroupa_imf_weights(masses, m_low=0.1, m_mid=0.5, m_high=100.0, a1=1.3, a2=2.3, total_mass=1e6):
    """Integrate Kroupa IMF across bins defined by midpoints of `masses` (normalized to total_mass Msun)."""
    # Normalization constant A: A * [int_{0.1}^{0.5} m^-a1 * m dm + 0.5^(a2-a1) int_{0.5}^{100} m^-a2 * m dm] = total_mass
    c2 = m_mid ** (a2 - a1)
    def int_mass(lo, hi, a):
        p = 2.0 - a
        return (hi ** p - lo ** p) / p
    norm_m = int_mass(m_low, m_mid, a1) + c2 * int_mass(m_mid, m_high, a2)
    A = total_mass / norm_m

    def int_num(lo, hi):
        n = 0.0
        if lo < m_mid:
            h = min(hi, m_mid)
            p = 1.0 - a1
            n += A * (h ** p - lo ** p) / p
        if hi > m_mid:
            l = max(lo, m_mid)
            p = 1.0 - a2
            n += A * c2 * (hi ** p - l ** p) / p
        return n

    edges = np.zeros(len(masses) + 1)
    edges[0] = max(m_low, masses[0] - 0.5 * (masses[1] - masses[0])) if len(masses) > 1 else m_low
    edges[-1] = min(m_high, masses[-1])
    for k in range(1, len(masses)):
        # geometric midpoint (standard for log-mass isochrone integration)
        edges[k] = np.sqrt(masses[k - 1] * masses[k])
    edges[0] = max(m_low, min(edges[0], masses[0] * 0.99))
    edges[-1] = min(m_high, max(edges[-1], masses[-1]))
    w = np.array([int_num(edges[k], edges[k + 1]) for k in range(len(masses))])
    return w

def build_isochrone(tracks, age_yr, n_sub=12):
    """Interpolate stellar tracks at age_yr using EEP alignment between adjacent initial masses.
    Returns arrays for living stars: m_ini, n_stars, mcurr, logL, logTeff, X, Y, C12, N14, O16.
    """
    m_list, mc_list, l_list, t_list = [], [], [], []
    x_list, y_list, c_list, n_list, o_list = [], [], [], [], []
    for k in range(len(tracks) - 1):
        tr0, tr1 = tracks[k], tracks[k + 1]
        m0, m1 = tr0["mass"], tr1["mass"]
        # Use geometric sub-grid of initial mass inside each interval [m0, m1]
        sub_m = np.geomspace(m0, m1, n_sub + 1)
        m_mids = np.sqrt(sub_m[:-1] * sub_m[1:])
        dm_lo, dm_hi = sub_m[:-1], sub_m[1:]
        # Interpolate along log(m)
        lm0, lm1 = np.log10(m0), np.log10(m1)
        for m, ml, mh in zip(m_mids, dm_lo, dm_hi):
            frac = (np.log10(m) - lm0) / (lm1 - lm0)
            # Handle tracks with slightly different EEP lengths (e.g. modc low-mass tracks)
            n0, n1 = len(tr0["age"]), len(tr1["age"])
            if n0 == n1:
                def tr_arr(tr, k):
                    return tr[k]
                a0, a1 = tr0["age"], tr1["age"]
                t0_d, t1_d = tr0, tr1
            else:
                n_com = max(n0, n1)
                u_com = np.linspace(0.0, 1.0, n_com)
                u0 = np.linspace(0.0, 1.0, n0)
                u1 = np.linspace(0.0, 1.0, n1)
                t0_d = {k: np.interp(u_com, u0, tr0[k]) for k in ("age", "mcurr", "logL", "logTeff", "X", "Y", "C12", "N14", "O16")}
                t1_d = {k: np.interp(u_com, u1, tr1[k]) for k in ("age", "mcurr", "logL", "logTeff", "X", "Y", "C12", "N14", "O16")}
                a0, a1 = t0_d["age"], t1_d["age"]
            # EEP-aligned age array for mass m
            a_eep = (1.0 - frac) * a0 + frac * a1
            if age_yr > a_eep[-1]:
                continue
            # Also handle slight non-monotonicity in age if any
            if age_yr <= a_eep[0]:
                idx = 0
                w = 0.0
            else:
                idx = int(np.searchsorted(a_eep, age_yr) - 1)
                idx = max(0, min(idx, len(a_eep) - 2))
                dt = a_eep[idx + 1] - a_eep[idx]
                w = (age_yr - a_eep[idx]) / dt if dt > 0 else 0.0
            def interp_var(key):
                v0 = (1.0 - frac) * t0_d[key][idx] + frac * t1_d[key][idx]
                v1 = (1.0 - frac) * t0_d[key][idx + 1] + frac * t1_d[key][idx + 1]
                return (1.0 - w) * v0 + w * v1
            # For linear mass/composition interpolation
            m_list.append((m, ml, mh))
            mc_list.append(interp_var("mcurr"))
            l_list.append(interp_var("logL"))
            t_list.append(interp_var("logTeff"))
            x_list.append(interp_var("X"))
            y_list.append(interp_var("Y"))
            c_list.append(interp_var("C12"))
            n_list.append(interp_var("N14"))
            o_list.append(interp_var("O16"))

    if not m_list:
        return None
    m_arr = np.array([x[0] for x in m_list])
    ml_arr = np.array([x[1] for x in m_list])
    mh_arr = np.array([x[2] for x in m_list])
    # Exact Kroupa 0.1-100 Msun weights for each [ml, mh] bin (1e6 Msun formed)
    m_low, m_mid, m_high, a1, a2 = 0.1, 0.5, 100.0, 1.3, 2.3
    c2 = m_mid ** (a2 - a1)
    norm_m = ((m_mid ** (2 - a1) - m_low ** (2 - a1)) / (2 - a1)
              + c2 * (m_high ** (2 - a2) - m_mid ** (2 - a2)) / (2 - a2))
    A = 1e6 / norm_m
    n_stars = np.zeros(len(m_arr))
    for i, (lo, hi) in enumerate(zip(ml_arr, mh_arr)):
        hi_c = min(hi, m_high)
        if hi_c <= lo:
            continue
        if lo < m_mid:
            h = min(hi_c, m_mid)
            n_stars[i] += A * (h ** (1 - a1) - lo ** (1 - a1)) / (1 - a1)
        if hi_c > m_mid:
            l = max(lo, m_mid)
            n_stars[i] += A * c2 * (hi_c ** (1 - a2) - l ** (1 - a2)) / (1 - a2)
    keep = n_stars > 0
    return {
        "m_ini": m_arr[keep],
        "n_stars": n_stars[keep],
        "mcurr": np.array(mc_list)[keep],
        "logL": np.array(l_list)[keep],
        "logTeff": np.array(t_list)[keep],
        "X": np.array(x_list)[keep],
        "Y": np.array(y_list)[keep],
        "C12": np.array(c_list)[keep],
        "N14": np.array(n_list)[keep],
        "O16": np.array(o_list)[keep],
    }

def planck_flam_pi(wave_A, teff):
    """Astrophysical flux pi * B_lambda(T) in erg/s/cm^2/A."""
    w_cm = wave_A * 1e-8
    c1 = 2.0 * H_PLANCK * (C_ANG_S * 1e-8) ** 2
    x = np.clip(H_PLANCK * (C_ANG_S * 1e-8) / (w_cm * 1.380649e-16 * teff), 1e-6, 700.0)
    b_lam_cm = c1 / (w_cm ** 5 * (np.exp(x) - 1.0))
    return np.pi * b_lam_cm * 1e-8

def synthesize_config(sb99_dir, cfg_name, ages_myr, n_sub=12):
    track_file, ifa_tag, lcb_tag, wr_ztag, xmwr, z_val = TRACK_CONFIGS[cfg_name]
    print(f"[SB99] Synthesizing {cfg_name} ({track_file}, ifa={ifa_tag}, Z={z_val}) ...", flush=True)
    t0 = time.time()
    wave_ifa = read_ifa_wave(sb99_dir)
    t_ifa, g_ifa, fl_ifa_l = read_ifa_grid(sb99_dir, ifa_tag, "line")
    _, _, fl_ifa_c = read_ifa_grid(sb99_dir, ifa_tag, "cont")
    logt_ifa = np.log10(t_ifa)

    w_lcb, t_lcb, g_lcb, fl_lcb = read_lcb97(sb99_dir, lcb_tag)
    logt_lcb = np.log10(t_lcb)
    # Precompute ionizing photon integral per unit surface area for each lcb model
    m_ion_lcb = w_lcb <= 911.75
    def q_per_cm2(w, fl, lam_max=911.75):
        m = w <= lam_max
        if np.sum(m) < 2:
            return 0.0
        return float(np.trapezoid(fl[m] * w[m] / (H_PLANCK * C_ANG_S), w[m]))
    q_lcb = np.array([q_per_cm2(w_lcb, fl_lcb[j], 911.75) for j in range(len(t_lcb))])
    # Precompute continuum-normalized lcb fluxes on wave_ifa and optical subset
    opt_mask = (w_lcb >= 900.0) & (w_lcb <= 7000.0)
    w_opt = w_lcb[opt_mask]
    # Anchor indices for FREELAM1
    lcb_on_ifa_l = np.zeros((len(t_lcb), len(wave_ifa)))
    lcb_on_ifa_c = np.zeros((len(t_lcb), len(wave_ifa)))
    # Vectorized interp later only for used indices
    lcb_cache = {}
    def get_lcb_ifa(j):
        if j not in lcb_cache:
            fl = fl_lcb[j]
            fl_l = np.interp(wave_ifa, w_lcb, fl)
            anc = []
            for lam in FREELAM1:
                k = int(np.argmin(np.abs(w_lcb - lam)))
                lo, hi = max(0, k - 1), min(len(w_lcb), k + 2)
                anc.append(np.log10(max(1e-30, np.mean(fl[lo:hi]))))
            fl_c = 10.0 ** np.interp(wave_ifa, FREELAM1, anc)
            lcb_cache[j] = (fl_l, fl_c)
        return lcb_cache[j]

    # PoWR WN & WC grids
    powr_wn = read_powr(sb99_dir, "WN", wr_ztag)
    powr_wc = read_powr(sb99_dir, "WC", wr_ztag)
    def prep_powr(models):
        out = []
        for teff, rad, w, fl in models:
            fl_ifa = np.interp(wave_ifa, w, fl)
            bb = planck_flam_pi(wave_ifa, teff)
            # Match SB99 galaxy.f line 5074: normalize blackbody at index 4049 (2920 A)
            fl_c = bb * (fl_ifa[4049] / max(bb[4049], 1e-30))
            fl_opt = np.interp(w_opt, w, fl)
            qh0 = q_per_cm2(w, fl, 911.75)
            qhe0 = q_per_cm2(w, fl, 504.26)
            out.append((np.log10(teff), fl_ifa, fl_c, fl_opt, qh0, qhe0))
        return out
    wn_prep = prep_powr(powr_wn)
    wc_prep = prep_powr(powr_wc)

    # Pauldrach WMbasic_OB for accurate Q(H^0)
    ob_ion = read_wmbasic_ob_ion(sb99_dir, wr_ztag)
    ob_logt = np.array([np.log10(x[0]) for x in ob_ion])
    ob_logg = np.array([x[1] for x in ob_ion])
    ob_qh0 = np.array([q_per_cm2(x[2], x[3], 911.75) for x in ob_ion])
    ob_qhe0 = np.array([q_per_cm2(x[2], x[3], 504.26) for x in ob_ion])
    ob_opt = np.array([np.interp(w_opt, x[2], x[3]) for x in ob_ion])

    tracks = read_track(sb99_dir, track_file)
    n_ages = len(ages_myr)
    uv_l = np.zeros((n_ages, len(wave_ifa)))
    uv_c = np.zeros((n_ages, len(wave_ifa)))
    opt_s = np.zeros((n_ages, len(w_opt)))
    q_h0 = np.zeros(n_ages)
    q_he0 = np.zeros(n_ages)
    l_bol = np.zeros(n_ages)

    for ia, a_myr in enumerate(ages_myr):
        iso = build_isochrone(tracks, a_myr * 1e6, n_sub=n_sub)
        if iso is None:
            continue
        m_ini = iso["m_ini"]
        n_st = iso["n_stars"]
        logL = iso["logL"]
        logT = iso["logTeff"]
        teff = 10.0 ** logT
        logg = np.log10(np.maximum(iso["mcurr"], 1e-3)) + 4.0 * logT - logL - 10.6
        # Star surface area 4*pi*R^2 [cm^2] via L = 4*pi*R^2 * sigma * T^4 (consistent with galaxy.f line 5057)
        area = (10.0 ** logL) * LSUN / (SIGMA_SB * teff ** 4)
        weight = area * n_st  # cm^2 per 1e6 Msun formed -> multiply by F_lambda [erg/s/cm^2/A] = erg/s/A
        l_bol[ia] = np.sum((10.0 ** logL) * LSUN * n_st)

        fl_l_tot = np.zeros(len(wave_ifa))
        fl_c_tot = np.zeros(len(wave_ifa))
        opt_tot = np.zeros(len(w_opt))
        qh0_tot = 0.0
        qhe0_tot = 0.0

        for j in range(len(m_ini)):
            w_j = weight[j]
            if w_j <= 0:
                continue
            lt = logT[j]
            lg = logg[j]
            tf = teff[j]
            mi = m_ini[j]

            # Wolf-Rayet branch (galaxy.f line 5061)
            is_wr = (lt > 4.4) and (iso["X"][j] < 0.4) and (mi >= xmwr)
            if is_wr:
                cnr = iso["C12"][j] / max(iso["N14"][j], 1e-6)
                coher = ((iso["C12"][j] / 12.0) + (iso["O16"][j] / 16.0)) / max(iso["Y"][j] / 4.0, 1e-6)
                pool = wn_prep if (iso["X"][j] > 0.1 or cnr < 10.0) else wc_prep
                best = min(pool, key=lambda p: abs(lt - p[0]))
                fl_l_tot += w_j * best[1]
                fl_c_tot += w_j * best[2]
                opt_tot += w_j * best[3]
                qh0_tot += w_j * best[4]
                qhe0_tot += w_j * best[5]
                continue

            # High-res WM-Basic UV branch (galaxy.f lines 5084-5119)
            use_kurucz = (tf < 2000.0) or (mi > 10.0 and tf < 22000.0) or (mi < 5.0) or (mi >= 5.0 and tf < 17000.0)
            if not use_kurucz:
                d = (lt - logt_ifa) ** 2 + 5.0 * (lg - g_ifa) ** 2
                idx = int(np.argmin(d))
                fl_l_tot += w_j * fl_ifa_l[idx]
                fl_c_tot += w_j * fl_ifa_c[idx]
            else:
                if tf < 2000.0:
                    bb = planck_flam_pi(wave_ifa, tf)
                    fl_l_tot += w_j * bb
                    fl_c_tot += w_j * bb
                else:
                    d_l = (lt - logt_lcb) ** 2 + 0.2 * (lg - g_lcb) ** 2
                    il = int(np.argmin(d_l))
                    fl_l, fl_c = get_lcb_ifa(il)
                    fl_l_tot += w_j * fl_l
                    fl_c_tot += w_j * fl_c

            # Broadband optical + ionizing continuum (WMbasic_OB for T >= 25 kK, else lcb97)
            if tf >= 25000.0 and len(ob_logt) > 0:
                # Match Teff strongly first (dlogT ~ 0.03 vs dlogg ~ 0.5)
                d_o = 100.0 * (lt - ob_logt) ** 2 + (lg - ob_logg) ** 2
                io = int(np.argmin(d_o))
                # Bolometric scaling (T/T_model)^4 to match continuous Teff between grid points
                # (exact renorm_at behavior in galaxy.f for smooth Q_H0 evolution)
                t_scale = (tf / (10.0 ** ob_logt[io])) ** 4
                opt_tot += w_j * ob_opt[io] * t_scale
                qh0_tot += w_j * ob_qh0[io] * t_scale
                qhe0_tot += w_j * ob_qhe0[io] * t_scale
            else:
                d_l = 100.0 * (lt - logt_lcb) ** 2 + (lg - g_lcb) ** 2
                il = int(np.argmin(d_l))
                t_scale = (tf / (10.0 ** logt_lcb[il])) ** 4
                opt_tot += w_j * fl_lcb[il, opt_mask] * t_scale
                qh0_tot += w_j * q_lcb[il] * t_scale

        uv_l[ia] = fl_l_tot
        uv_c[ia] = fl_c_tot
        opt_s[ia] = opt_tot
        q_h0[ia] = qh0_tot
        q_he0[ia] = qhe0_tot

    print(f"  done in {time.time()-t0:.1f}s | age=2Myr log10(Q_H0)={np.log10(max(q_h0[np.argmin(np.abs(ages_myr-2.0))],1)):.3f}", flush=True)
    return {
        "wave_uv": wave_ifa,
        "wave_opt": w_opt,
        "ages_myr": ages_myr,
        "uv_line": uv_l,     # erg/s/A per 1e6 Msun formed
        "uv_cont": uv_c,     # erg/s/A per 1e6 Msun formed
        "opt_sed": opt_s,    # erg/s/A per 1e6 Msun formed
        "q_h0": q_h0,        # s^-1 per 1e6 Msun formed
        "q_he0": q_he0,      # s^-1 per 1e6 Msun formed
        "l_bol": l_bol,      # erg/s per 1e6 Msun formed
        "z_val": z_val,
        "ifa_tag": ifa_tag,
        "track_file": track_file,
    }

def validate_against_standard(sb99_dir, std_dir):
    """Compare our pure-Python Z0140v00 synthesis directly to STScI standard.ifaspec & standard.quanta."""
    # standard.input uses IZ=54 -> Z0140v00.txt, Kroupa 1.3/2.3 [0.1,0.5,100], 1e6 Msun instant burst
    test_ages = np.array([2.01, 4.01, 6.01, 8.01, 10.01, 14.01, 20.01, 30.01, 40.01])
    res = synthesize_config(sb99_dir, "geneva_v00_z014", test_ages, n_sub=16)

    # Parse standard.ifaspec
    std_ifa = {}
    with open(os.path.join(std_dir, "standard.ifaspec")) as f:
        for line in f:
            ps = line.split()
            if len(ps) == 4:
                try:
                    t = float(ps[0]) / 1e6
                    w, logl, norm = float(ps[1]), float(ps[2]), float(ps[3])
                    std_ifa.setdefault(round(t, 2), []).append((w, logl, norm))
                except ValueError:
                    pass
    # Parse standard.quanta
    std_q = {}
    with open(os.path.join(std_dir, "standard.quanta")) as f:
        for line in f:
            ps = line.split()
            if len(ps) == 8:
                try:
                    std_q[round(float(ps[0]) / 1e6, 2)] = (float(ps[1]), float(ps[7]))
                except ValueError:
                    pass

    print("\n=== VALIDATION vs STScI official standard.ifaspec & standard.quanta (Z0140v00) ===")
    print(f"{'Age[Myr]':>8s} {'dlogQ_H0':>9s} {'dlogL_1500':>11s} {'RMS(norm)':>10s} {'RMS_CIV':>9s} {'RMS_NV':>9s} {'RMS_SiIV':>9s}")
    w_uv = res["wave_uv"]
    # Note standard.ifaspec includes nebular continuum in total logL, whereas res['uv_line'] is pure stellar.
    # For pure stellar normalized profile check, compare norm ratios directly at ages >= 4 Myr (and report 2 Myr too).
    for ia, a in enumerate(test_ages):
        key = round(float(a), 2)
        if key not in std_ifa:
            continue
        arr = np.array(std_ifa[key])
        logl_std = arr[:, 1]
        norm_std = arr[:, 2]
        # Pure stellar comparison
        my_logl = np.log10(np.maximum(res["uv_line"][ia], 1e-30))
        my_norm = res["uv_line"][ia] / np.maximum(res["uv_cont"][ia], 1e-30)
        i1500 = int(np.argmin(np.abs(w_uv - 1500.0)))
        dlogl = my_logl[i1500] - logl_std[i1500]
        # Compare normalized flux across 1220-1800 A (masking 1215 +/- 10 A)
        m_all = (w_uv >= 1230) & (w_uv <= 1800)
        m_civ = (w_uv >= 1530) & (w_uv <= 1565)
        m_nv = (w_uv >= 1228) & (w_uv <= 1252)
        m_siiv = (w_uv >= 1380) & (w_uv <= 1412)
        rms_all = np.sqrt(np.mean((my_norm[m_all] - norm_std[m_all]) ** 2))
        rms_civ = np.sqrt(np.mean((my_norm[m_civ] - norm_std[m_civ]) ** 2))
        rms_nv = np.sqrt(np.mean((my_norm[m_nv] - norm_std[m_nv]) ** 2))
        rms_siiv = np.sqrt(np.mean((my_norm[m_siiv] - norm_std[m_siiv]) ** 2))
        # Closest age in standard.quanta
        qk = min(std_q.keys(), key=lambda x: abs(x - a))
        dq = np.log10(max(res["q_h0"][ia], 1.0)) - std_q[qk][0]
        print(f"{a:8.2f} {dq:+9.3f} {dlogl:+11.3f} {rms_all:10.4f} {rms_civ:9.4f} {rms_nv:9.4f} {rms_siiv:9.4f}")

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sb99-dir", default=".tmp/PC-010936/sb99/full")
    ap.add_argument("--std-dir", default=".tmp/PC-010936/sb99/standard")
    ap.add_argument("--out-dir", default=".tmp/PC-010936/sb99_ssp")
    ap.add_argument("--validate-only", action="store_true")
    ap.add_argument("--n-sub", type=int, default=16)
    ap.add_argument("--configs", nargs="*", default=list(TRACK_CONFIGS.keys()))
    args = ap.parse_args()

    if args.validate_only:
        validate_against_standard(args.sb99_dir, args.std_dir)
        return

    os.makedirs(args.out_dir, exist_ok=True)
    # Dense age grid: 0.25 Myr steps 0.5-10 Myr, 0.5 Myr 10-20, 1 Myr 20-40, 2.5 Myr 40-100, 10 Myr 100-200
    ages = np.unique(np.concatenate([
        np.arange(0.5, 10.01, 0.25),
        np.arange(10.5, 20.01, 0.5),
        np.arange(21.0, 40.01, 1.0),
        np.arange(42.5, 100.01, 2.5),
        np.arange(110.0, 200.01, 10.0),
    ]))
    print(f"Synthesizing {len(ages)} ages ({ages[0]}..{ages[-1]} Myr) x {len(args.configs)} configs, n_sub={args.n_sub}")
    for cfg in args.configs:
        res = synthesize_config(args.sb99_dir, cfg, ages, n_sub=args.n_sub)
        out = os.path.join(args.out_dir, f"sb99_{cfg}.npz")
        np.savez_compressed(
            out,
            wave_uv=res["wave_uv"].astype(np.float64),
            wave_opt=res["wave_opt"].astype(np.float64),
            ages_myr=res["ages_myr"].astype(np.float64),
            uv_line=res["uv_line"].astype(np.float64),
            uv_cont=res["uv_cont"].astype(np.float64),
            opt_sed=res["opt_sed"].astype(np.float64),
            q_h0=res["q_h0"].astype(np.float64),
            q_he0=res["q_he0"].astype(np.float64),
            l_bol=res["l_bol"].astype(np.float64),
            z_val=res["z_val"],
        )
        print(f"  saved {out} ({os.path.getsize(out)/1e6:.2f} MB)", flush=True)

if __name__ == "__main__":
    main()
