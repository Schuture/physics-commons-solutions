#!/usr/bin/env python3
"""
Pillar 1 & Pillar 2 for PC-002662 (Revised):
Multi-Spacecraft Magnetotail Energy-Flux Partitioning and Electromagnetic
Fluctuation Diagnostics across the 13 Original MMS + THEMIS Crossings
(X_GSM = -24.15 to -8.62 R_E) plus a Same-Mission THEMIS Conjunction Extension
(THB_20090227 at -20.06 R_E and THC_20090317 at -15.48 R_E).

Revisions addressing Review Round 1:
  1. Flow direction, signed X fluxes, and mission confounding:
     - Computes signed v_x distributions, signed X fluxes (K_{i,x}, H_{i,x}, H_{e,x},
       Q_{NT,x}, S_x), and sample-conditioned Earthward (v_x > 0) vs. tailward (v_x < 0)
       budgets for all 13 original crossings.
     - Explicitly separates MMS (all 5 mid-tail events + MMS_20190831; 4/5 mid-tail net
       tailward, with MMS_20170706 and MMS_20170801 100% tailward) from THEMIS (1 transition
       + all 6 braking events), withdrawing the cross-mission mid-tail-to-braking drop.
     - Evaluates THB_20090227 (-20.06 R_E, 96.5% Earthward) and THC_20090317 (-15.48 R_E,
       76.2% Earthward) from the exact same THEMIS conjunction intervals in a separate
       same-mission extension (themis_same_mission_conjunctions.csv) to test mid-tail-to-braking
       energy-flux partitioning on identical instruments with Earthward flow.
  2. Matched cross-mission suprathermal limits & unbiased power-law quadrature:
     - Evaluates both MMS FEEPS and THEMIS SST strictly over common interior bounds:
         * Ions:      [77, 300] keV (MMS FEEPS clean CH_2+ starts 75.6/77.7 keV; SST 71-424 keV)
         * Electrons: [60, 300] keV (MMS FEEPS top_2/bot_2 clean start 58.0 keV; SST 52-408 keV)
     - Uses exact piecewise power-law (8-point Gauss-Legendre in ln E) quadrature to eliminate
       the +21%-26% linear-trapezoidal overestimation bias on coarse log-spaced THEMIS SST bins
       relative to finer MMS FEEPS bins; separates ion vs. electron suprathermal fluxes
       (Q_{NT,i}, Q_{NT,e}).
     - Exports matched_energy_sensitivity.csv comparing piecewise power-law [77,300]/[60,300],
       linear trapezoidal [77,300]/[60,300], power-law [80,300]/[60,300], uniform power-law
       [80,300]/[80,300], and discrete channel thresholds >=70 and >=75 keV ions / >=50 keV elec.
  3. Multi-diagnostic wave-mode tests (withdrawing field-aligned KAW radiation claim):
     - Evaluates both spacecraft-frame S_wave = (dE x dB)/mu_0 and plasma-rest-frame
       S'_wave = (dE' x dB)/mu_0 (removing high-frequency convective -d(v_i x B)) across
       f_c in {0.02, 0.05, 0.10, 0.20} Hz strictly over edge-trimmed, 2 s gap-buffered samples.
     - Compares <|S_{w,||}|/|S_w|> against both the 3D isotropic null (0.500) and a 10-shift
       circular-permutation uncorrelated surrogate null in the local field-aligned frame.
     - Computes net signed parallel flux <S_{w,||}>, 20 s sliding-window coherent wave-packet
       fraction, orthogonal dE'_perp-dB_perp Welch coherence & cross-spectral phase, plasma beta_i,
       observed magnetic compressibility C_B vs. KAW beta prediction C_{B,KAW}, density-B_||
       correlation r(dn_e, dB_||), and transverse magnetic ellipticity.

Outputs (written into the directory containing this script):
  - mms_themis_budget.json
  - radial_energy_budget.csv
  - poynting_cutoff_sensitivity.csv
  - matched_energy_sensitivity.csv
  - themis_same_mission_conjunctions.csv
"""
import csv
import datetime as dt
import itertools
import json
import os
import re
import subprocess
import urllib.request
import numpy as np
from scipy import signal

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
SLICED_DIR = "./.tmp/PC-002662/sliced"
RAW_DIR = "./.tmp/PC-002662/raw_cdf"

E_CHG = 1.602176634e-19
M_P = 1.67262192369e-27
M_E = 9.1093837015e-31
C_LIG = 2.99792458e8
MU_0 = 4.0 * np.pi * 1e-7
R_E_KM = 6371.2
R_E_WGS84_KM = 6378.137

# Primary strictly-matched cross-mission suprathermal energy bounds (keV)
MATCH_ION_LO, MATCH_ION_HI = 77.0, 300.0
MATCH_ELEC_LO, MATCH_ELEC_HI = 60.0, 300.0

LASP_API = "https://lasp.colorado.edu/mms/sdc/public/files/api/v1"
S3_THEMIS = "https://gov-nasa-hdrl-data1.s3.amazonaws.com/spdf/cdaweb/data/themis"

# Precomputed 8-point Gauss-Legendre nodes/weights on [0, 1] for exact piecewise power-law quadrature
_GL_XI, _GL_WI = np.polynomial.legendre.leggauss(8)
_GL_U = 0.5 * (_GL_XI + 1.0)
_GL_W = 0.5 * _GL_WI

MMS_EVENTS = [
    {"name": "MMS_20170706", "t0": "20170706T153600Z", "t1": "20170706T154100Z", "has_feeps": True},
    {"name": "MMS_20170726", "t0": "20170726T072615Z", "t1": "20170726T073100Z", "has_feeps": True},
    {"name": "MMS_20170801", "t0": "20170801T112315Z", "t1": "20170801T112745Z", "has_feeps": True},
    {"name": "MMS_20170711", "t0": "20170711T223130Z", "t1": "20170711T223630Z", "has_feeps": True},
    {"name": "MMS_20170528", "t0": "20170528T035700Z", "t1": "20170528T040100Z", "has_feeps": True},
    {"name": "MMS_20190831", "t0": "20190831T115450Z", "t1": "20190831T115910Z", "has_feeps": False},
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

# Same-mission THEMIS mid-tail/transition probes from the exact same 2009-02-27 and 2009-03-17 conjunction windows
THEMIS_CONJ_EXTENSION = [
    {"name": "THB_20090227", "sc": "THB", "t0": "20090227T074500Z", "t1": "20090227T080500Z", "conj": "2009-02-27"},
    {"name": "THC_20090317", "sc": "THC", "t0": "20090317T054000Z", "t1": "20090317T061000Z", "conj": "2009-03-17"},
]


def parse_iso(s):
    return dt.datetime.strptime(s, "%Y%m%dT%H%M%SZ").replace(tzinfo=dt.timezone.utc).timestamp()


def ensure_mms_npz(ev):
    os.makedirs(SLICED_DIR, exist_ok=True)
    out_npz = os.path.join(SLICED_DIR, f"{ev['name']}.npz")
    if os.path.exists(out_npz) and os.path.getsize(out_npz) > 1000:
        return out_npz
    import cdflib
    os.makedirs(RAW_DIR, exist_ok=True)
    t0_ts, t1_ts = parse_iso(ev["t0"]), parse_iso(ev["t1"])
    date_str = f"{ev['t0'][0:4]}-{ev['t0'][4:6]}-{ev['t0'][6:8]}"
    d0 = dt.datetime.strptime(date_str, "%Y-%m-%d")
    d1 = d0 + dt.timedelta(days=1)

    def qfiles(inst, rate, desc):
        q = f"sc_id=mms1&instrument_id={inst}&data_rate_mode={rate}&data_level=l2&start_date={d0:%Y-%m-%d}&end_date={d1:%Y-%m-%d}"
        if desc:
            q += f"&descriptor={desc}"
        return json.loads(urllib.request.urlopen(f"{LASP_API}/file_info/science?{q}", timeout=30).read().decode()).get("files", [])

    def sel_files(files, is_daily=False):
        if is_daily:
            day_s = dt.datetime.fromtimestamp(t0_ts, tz=dt.timezone.utc).strftime("%Y%m%d")
            cands = [f["file_name"] for f in files if f"_{day_s}_" in f["file_name"]]
            return sorted(cands)[-1:] if cands else []
        by_ts = {}
        for f in files:
            m = re.search(r"_(\d{14})_v", f["file_name"])
            if m:
                ts = dt.datetime.strptime(m.group(1), "%Y%m%d%H%M%S").replace(tzinfo=dt.timezone.utc).timestamp()
                by_ts[ts] = f["file_name"]
        sel, prev = [], None
        for ts, fn in sorted(by_ts.items()):
            if ts <= t0_ts:
                prev = fn
            elif ts <= t1_ts:
                sel.append(fn)
        return ([prev] if prev else []) + sel

    def dl(fn):
        p = os.path.join(RAW_DIR, fn)
        if not (os.path.exists(p) and os.path.getsize(p) > 1000):
            subprocess.run(["curl", "-4", "-fsSL", "--retry", "4", "-o", p, f"{LASP_API}/download/science?file={fn}"], check=True)
        return p

    def load_cat(fnames, ep_var, vlist, stride=1, rm=True):
        ts_a, da = [], {v: [] for v in vlist}
        for fn in fnames:
            p = dl(fn)
            c = cdflib.CDF(p)
            t = np.asarray(cdflib.cdfepoch.unixtime(c.varget(ep_var)), dtype=np.float64)
            m = (t >= t0_ts) & (t <= t1_ts)
            if np.any(m):
                idx = np.where(m)[0][::stride]
                ts_a.append(t[idx])
                for v in vlist:
                    da[v].append(np.asarray(c.varget(v), dtype=np.float64)[idx])
            if rm and os.path.exists(p):
                os.remove(p)
        if not ts_a:
            return np.array([]), {v: np.array([]) for v in vlist}
        tc = np.concatenate(ts_a)
        o = np.argsort(tc)
        return tc[o], {v: np.concatenate(da[v], axis=0)[o] for v in vlist}

    arrs = {}
    tB, dB = load_cat(sel_files(qfiles("fgm", "brst", None)), "Epoch", ["mms1_fgm_b_gse_brst_l2"], stride=4)
    arrs["tB"], arrs["B_gse_nT"] = tB, dB["mms1_fgm_b_gse_brst_l2"][:, :3]
    tR, dR = load_cat(sel_files(qfiles("mec", "srvy", "ephts04d"), True), "Epoch", ["mms1_mec_r_gsm"])
    arrs["tR"], arrs["R_gsm_km"] = tR, dR["mms1_mec_r_gsm"]
    tI, dI = load_cat(sel_files(qfiles("fpi", "brst", "dis-moms")), "Epoch",
                      ["mms1_dis_numberdensity_brst", "mms1_dis_bulkv_gse_brst", "mms1_dis_temppara_brst", "mms1_dis_tempperp_brst"])
    arrs["tI"], arrs["ni_cm3"], arrs["vi_gse_kms"] = tI, dI["mms1_dis_numberdensity_brst"], dI["mms1_dis_bulkv_gse_brst"]
    arrs["Ti_para_eV"], arrs["Ti_perp_eV"] = dI["mms1_dis_temppara_brst"], dI["mms1_dis_tempperp_brst"]
    tEm, dEm = load_cat(sel_files(qfiles("fpi", "brst", "des-moms")), "Epoch",
                        ["mms1_des_numberdensity_brst", "mms1_des_bulkv_gse_brst", "mms1_des_temppara_brst", "mms1_des_tempperp_brst"])
    arrs["tEm"], arrs["ne_cm3"], arrs["ve_gse_kms"] = tEm, dEm["mms1_des_numberdensity_brst"], dEm["mms1_des_bulkv_gse_brst"]
    arrs["Te_para_eV"], arrs["Te_perp_eV"] = dEm["mms1_des_temppara_brst"], dEm["mms1_des_tempperp_brst"]
    tEdp, dEdp = load_cat(sel_files(qfiles("edp", "fast", "dce"), True), "mms1_edp_epoch_fast_l2", ["mms1_edp_dce_gse_fast_l2"])
    arrs["tEdp"], arrs["E_gse_mVm"] = tEdp, dEdp["mms1_edp_dce_gse_fast_l2"]
    for sp_nm, pref, sids in [("electron", "fe", (2, 3, 4, 5, 9, 10, 11, 12)), ("ion", "fi", (6, 7, 8))]:
        fs = sel_files(qfiles("feeps", "brst", sp_nm))
        if ev["has_feeps"] and fs:
            p0 = dl(fs[0])
            c0 = cdflib.CDF(p0)
            z0 = c0.cdf_info().zVariables
            sens = [(tb, sid) for tb in ("top", "bottom") for sid in sids if f"mms1_epd_feeps_brst_l2_{sp_nm}_{tb}_intensity_sensorid_{sid}" in z0]
            ivars = [f"mms1_epd_feeps_brst_l2_{sp_nm}_{tb}_intensity_sensorid_{sid}" for tb, sid in sens]
            for tb, sid in sens:
                for knd in ("centroid", "lower_bound", "upper_bound"):
                    en = f"mms1_epd_feeps_brst_l2_{sp_nm}_{tb}_energy_{knd}_sensorid_{sid}"
                    if en in z0:
                        arrs[f"{pref}_{tb}_{sid}_E_{knd}"] = np.asarray(c0.varget(en), dtype=np.float64)
            tF, dF = load_cat(fs, "epoch", ivars)
            arrs["tFe" if pref == "fe" else "tFi"] = tF
            for (tb, sid), v in zip(sens, ivars):
                arrs[f"{pref}_{tb}_{sid}_I"] = dF[v]
        else:
            arrs["tFe" if pref == "fe" else "tFi"] = np.array([])
    np.savez_compressed(out_npz, **arrs)
    return out_npz


def ensure_themis_npz(ev):
    os.makedirs(SLICED_DIR, exist_ok=True)
    out_npz = os.path.join(SLICED_DIR, f"{ev['name']}.npz")
    if os.path.exists(out_npz) and os.path.getsize(out_npz) > 1000:
        return out_npz
    import cdflib
    os.makedirs(RAW_DIR, exist_ok=True)
    sc = ev["sc"].lower()
    day, yr, ym01 = ev["t0"][:8], ev["t0"][:4], ev["t0"][:6] + "01"
    t0_ts, t1_ts = parse_iso(ev["t0"]), parse_iso(ev["t1"])

    def s3get(key, fn):
        p = os.path.join(RAW_DIR, fn)
        if not (os.path.exists(p) and os.path.getsize(p) > 1000):
            subprocess.run(["curl", "-4", "-fsSL", "--retry", "4", "-o", p, f"{S3_THEMIS}/{key}"], check=True)
        return p

    pf = s3get(f"{sc}/l2/fgm/{yr}/{sc}_l2_fgm_{day}_v01.cdf", f"{sc}_fgm_{day}.cdf")
    pe = s3get(f"{sc}/l2/efi/{yr}/{sc}_l2_efi_{day}_v01.cdf", f"{sc}_efi_{day}.cdf")
    pm = s3get(f"{sc}/l2/mom/{yr}/{sc}_l2_mom_{day}_v01.cdf", f"{sc}_mom_{day}.cdf")
    ps = s3get(f"{sc}/l2/sst/{yr}/{sc}_l2_sst_{day}_v01.cdf", f"{sc}_sst_{day}.cdf")
    po = s3get(f"{sc}/ssc/{yr}/{sc}_or_ssc_{ym01}_v01.cdf", f"{sc}_ssc_{ym01}.cdf")
    arrs = {}
    c = cdflib.CDF(pf); t = np.asarray(c.varget(f"{sc}_fgl_time"), float); m = (t >= t0_ts) & (t <= t1_ts)
    arrs["tB"], arrs["B_gsm_nT"] = t[m], np.asarray(c.varget(f"{sc}_fgl_gsm"), float)[m]
    c = cdflib.CDF(pe); t = np.asarray(c.varget(f"{sc}_eff_dot0_time"), float); m = (t >= t0_ts) & (t <= t1_ts)
    arrs["tE"], arrs["E_gsm_mVm"] = t[m], np.asarray(c.varget(f"{sc}_eff_dot0_gsm"), float)[m]
    c = cdflib.CDF(po); t = np.asarray(cdflib.cdfepoch.unixtime(c.varget("Epoch")), float); m = (t >= t0_ts - 600) & (t <= t1_ts + 600)
    arrs["tR"], arrs["R_gsm_RE"] = t[m], np.asarray(c.varget("XYZ_GSM"), float)[m]
    c = cdflib.CDF(pm)
    ti = np.asarray(c.varget(f"{sc}_peim_time"), float); mi = (ti >= t0_ts) & (ti <= t1_ts)
    arrs["tI"], arrs["ni_cm3"] = ti[mi], np.asarray(c.varget(f"{sc}_peim_density"), float)[mi]
    arrs["Ti3_eV"], arrs["vi_gsm_kms"] = np.asarray(c.varget(f"{sc}_peim_t3_mag"), float)[mi], np.asarray(c.varget(f"{sc}_peim_velocity_gsm"), float)[mi]
    te = np.asarray(c.varget(f"{sc}_peem_time"), float); me = (te >= t0_ts) & (te <= t1_ts)
    arrs["tEm"], arrs["ne_cm3"] = te[me], np.asarray(c.varget(f"{sc}_peem_density"), float)[me]
    arrs["Te3_eV"], arrs["ve_gsm_kms"] = np.asarray(c.varget(f"{sc}_peem_t3_mag"), float)[me], np.asarray(c.varget(f"{sc}_peem_velocity_gsm"), float)[me]
    c = cdflib.CDF(ps)
    for tag in ("psif", "pseb", "psef"):
        ts = np.asarray(c.varget(f"{sc}_{tag}_time"), float); ms = (ts >= t0_ts) & (ts <= t1_ts)
        arrs[f"t_{tag}"] = ts[ms]
        arrs[f"{tag}_eflux"] = np.asarray(c.varget(f"{sc}_{tag}_en_eflux"), float)[ms]
        arrs[f"{tag}_E_eV"] = np.asarray(c.varget(f"{sc}_{tag}_en_eflux_yaxis"), float)[ms]
    for p in (pf, pe, pm, ps, po):
        if os.path.exists(p):
            os.remove(p)
    np.savez_compressed(out_npz, **arrs)
    return out_npz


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


def integrate_spectrum(E_keV, J_m2_s_sr_keV, mass_kg, Elo_keV, Ehi_keV, method="plaw"):
    """
    Integrate suprathermal n_NT [m^-3] and U_NT [J/m^3] over [Elo_keV, Ehi_keV]:
      - method='plaw': exact piecewise power-law (log-log) 8-point Gauss-Legendre quadrature
        with power-law endpoint interpolation at Elo_keV, Ehi_keV (eliminates coarse-bin
        trapezoidal overestimation bias on THEMIS SST vs. finer MMS FEEPS).
      - method='trap': linear trapezoidal quadrature with power-law endpoint interpolation.
      - method='disc': discrete channel-center trapezoidal integration keeping Elo <= E <= Ehi.
    """
    m = np.isfinite(E_keV) & np.isfinite(J_m2_s_sr_keV) & (E_keV > 0) & (J_m2_s_sr_keV >= 0)
    if np.sum(m) < 2:
        return np.nan, np.nan
    order = np.argsort(E_keV[m])
    ev = E_keV[m][order]
    jv = J_m2_s_sr_keV[m][order]

    if method == "disc":
        ms = (ev >= Elo_keV) & (ev <= Ehi_keV)
        if np.sum(ms) < 2:
            return np.nan, np.nan
        eg, jg = ev[ms], jv[ms]
        vg = rel_speed_m_s(eg * 1e3, mass_kg)
        return (4.0 * np.pi * np.trapezoid(jg / vg, eg),
                4.0 * np.pi * np.trapezoid((eg * 1e3 * E_CHG) * jg / vg, eg))

    lo, hi = max(Elo_keV, ev[0]), min(Ehi_keV, ev[-1])
    if hi <= lo:
        return np.nan, np.nan

    def interp_J(et):
        idx = np.searchsorted(ev, et)
        if idx == 0:
            return jv[0]
        if idx >= len(ev):
            return jv[-1]
        e0, e1, j0, j1 = ev[idx - 1], ev[idx], jv[idx - 1], jv[idx]
        if abs(e1 - e0) < 1e-12:
            return 0.5 * (j0 + j1)
        if j0 > 0 and j1 > 0:
            w = (np.log(et) - np.log(e0)) / (np.log(e1) - np.log(e0))
            return float(np.exp((1.0 - w) * np.log(j0) + w * np.log(j1)))
        w = (et - e0) / (e1 - e0)
        return float((1.0 - w) * j0 + w * j1)

    inner = (ev > lo) & (ev < hi)
    eg = np.concatenate([[lo], ev[inner], [hi]])
    jg = np.concatenate([[interp_J(lo)], jv[inner], [interp_J(hi)]])

    if method == "trap":
        vg = rel_speed_m_s(eg * 1e3, mass_kg)
        return (4.0 * np.pi * np.trapezoid(jg / vg, eg),
                4.0 * np.pi * np.trapezoid((eg * 1e3 * E_CHG) * jg / vg, eg))

    # Exact piecewise power-law Gauss-Legendre quadrature
    n_acc, u_acc = 0.0, 0.0
    for k in range(len(eg) - 1):
        e0, e1, j0, j1 = eg[k], eg[k + 1], jg[k], jg[k + 1]
        if e1 <= e0 or (j0 == 0.0 and j1 == 0.0):
            continue
        if j0 > 0.0 and j1 > 0.0:
            ln0, ln1 = np.log(e0), np.log(e1)
            dln = ln1 - ln0
            ek = np.exp(ln0 + _GL_U * dln)
            jk = np.exp(np.log(j0) + _GL_U * (np.log(j1) - np.log(j0)))
            vk = rel_speed_m_s(ek * 1e3, mass_kg)
            n_acc += float(np.sum(_GL_W * (jk / vk) * ek)) * dln
            u_acc += float(np.sum(_GL_W * ((ek * 1e3 * E_CHG) * jk / vk) * ek)) * dln
        else:
            de = e1 - e0
            ek = e0 + _GL_U * de
            jk = j0 + _GL_U * (j1 - j0)
            vk = rel_speed_m_s(ek * 1e3, mass_kg)
            n_acc += float(np.sum(_GL_W * (jk / vk))) * de
            u_acc += float(np.sum(_GL_W * ((ek * 1e3 * E_CHG) * jk / vk))) * de
    return 4.0 * np.pi * n_acc, 4.0 * np.pi * u_acc


def integrate_themis_sst(d, tag, mass_kg, Elo_keV, Ehi_keV, method="plaw"):
    t = d[f"t_{tag}"]
    eflux = d[f"{tag}_eflux"]
    E_eV = d[f"{tag}_E_eV"]
    if len(t) == 0:
        return t, np.array([]), np.array([])
    n_nt = np.full(len(t), np.nan)
    U_nt = np.full(len(t), np.nan)
    for k in range(len(t)):
        es, jes = E_eV[k], eflux[k]
        m = np.isfinite(es) & np.isfinite(jes) & (es > 0) & (jes >= 0)
        if np.sum(m) < 2:
            continue
        e_keV = es[m] * 1e-3
        j_m2_keV = (jes[m] / e_keV) * 1e4
        n_nt[k], U_nt[k] = integrate_spectrum(e_keV, j_m2_keV, mass_kg, Elo_keV, Ehi_keV, method=method)
    return t, n_nt, U_nt


def integrate_mms_feeps(d, is_electron, Elo_keV, Ehi_keV, method="plaw", all_clean_eyes=False):
    """Integrate clean MMS FEEPS sensors (primary: top_2/bot_2 elec, top_6/bot_6 ion; optional all active clean eyes)."""
    mass_kg = M_E if is_electron else M_P
    t = d["tFe"] if is_electron else d["tFi"]
    if len(t) == 0:
        return t, np.array([]), np.array([])
    pref = "fe" if is_electron else "fi"
    if all_clean_eyes:
        sids = (2, 3, 4, 5, 9, 10, 11, 12) if is_electron else (6, 7, 8)
        specs = [(tb, sid, 0 if (is_electron and tb == "bottom" and sid == 2) else 1) for tb in ("top", "bottom") for sid in sids]
    else:
        specs = [("top", 2, 1), ("bottom", 2, 0)] if is_electron else [("top", 6, 1), ("bottom", 6, 1)]
    ch_bins = {}
    for tb, sid, ch_min in specs:
        ik, ek = f"{pref}_{tb}_{sid}_I", f"{pref}_{tb}_{sid}_E_centroid"
        if ik not in d or ek not in d:
            continue
        I_arr, E_arr = d[ik], d[ek]
        if all_clean_eyes and float(np.nanmax(np.where(np.isfinite(I_arr), I_arr, 0.0))) <= 0.0:
            continue
        for c in range(ch_min, len(E_arr)):
            e_val = float(E_arr[c])
            if not np.isfinite(e_val) or e_val <= 0:
                continue
            bkey = round(e_val / 2.0) * 2.0
            ch_bins.setdefault(bkey, []).append((e_val, I_arr[:, c]))
    if len(ch_bins) < 2:
        return t, np.array([]), np.array([])
    bkeys = sorted(ch_bins.keys())
    E_vec = np.array([np.mean([e for e, _ in ch_bins[k]]) for k in bkeys])
    J_mat = np.empty((len(t), len(bkeys)), dtype=np.float64)
    for j, k in enumerate(bkeys):
        cols = np.column_stack([arr for _, arr in ch_bins[k]])
        cols = np.where((cols >= 0) & (cols < 1e10), cols, np.nan)
        with np.errstate(all="ignore"):
            J_mat[:, j] = np.nanmean(cols, axis=1)
    J_mat *= 1e4
    n_nt = np.full(len(t), np.nan)
    U_nt = np.full(len(t), np.nan)
    for k in range(len(t)):
        n_nt[k], U_nt[k] = integrate_spectrum(E_vec, J_mat[k], mass_kg, Elo_keV, Ehi_keV, method=method)
    return t, n_nt, U_nt


def poynting_fluctuation_diagnostics(t, B, E, vi, ne_ts, vA, beta_i, Te_over_Ti, valid_E_src=None, cutoffs=(0.02, 0.05, 0.10, 0.20)):
    """
    Multi-diagnostic electromagnetic fluctuation & wave-mode evaluation:
      - Method A (frozen-in): S_conv = ((-vi x B) x B)/mu_0 vs S_nonconv
      - Method B (Butterworth high-pass split across cutoffs f_c):
          * Spacecraft-frame S_wave = (dE x dB)/mu_0 AND plasma-rest-frame S'_wave = (dE' x dB)/mu_0
          * Observed <|S_{w,||}|/|S_w|> vs 3D isotropic null (0.500) and 10-shift circular-permutation
            uncorrelated surrogate null in local FAC frame
          * Net signed parallel flux <S_{w,||}>, 20 s sliding-window coherent wave-packet fraction,
            orthogonal dE'_perp-dB_perp correlation, Welch cross-coherence & cross-spectral phase
          * Magnetic compressibility C_B vs KAW beta prediction C_{B,KAW}, dn_e-dB_|| correlation,
            transverse magnetic ellipticity, and |dE_|||/|dE_perp|.
    """
    dt_med = float(np.median(np.diff(t)))
    fs = 1.0 / dt_med
    t_u = np.linspace(t[0], t[-1], len(t))

    raw_valid = np.all(np.isfinite(B), axis=1) & np.all(np.isfinite(E), axis=1) & np.all(np.isfinite(vi), axis=1)
    if valid_E_src is not None:
        raw_valid &= np.asarray(valid_E_src, dtype=bool)
    idx_nn = np.clip(np.searchsorted(t, t_u), 0, len(t) - 1)
    valid_u = raw_valid[idx_nn].copy()
    if np.sum(valid_u) < 32:
        return None

    good_idx = np.where(valid_u)[0]
    i0, i1 = int(good_idx[0]), int(good_idx[-1]) + 1
    t_u = t_u[i0:i1]
    valid_u = valid_u[i0:i1]

    Bu = interp_clean(t_u, t[np.all(np.isfinite(B), axis=1)], B[np.all(np.isfinite(B), axis=1)])
    viu = interp_clean(t_u, t[np.all(np.isfinite(vi), axis=1)], vi[np.all(np.isfinite(vi), axis=1)])
    Eu = interp_clean(t_u, t[raw_valid], E[raw_valid])
    neu = interp_clean(t_u, t[np.isfinite(ne_ts)], ne_ts[np.isfinite(ne_ts)])
    for arr in (Bu, Eu, viu):
        for j in range(3):
            m = np.isfinite(arr[:, j])
            if not np.all(m) and np.sum(m) >= 2:
                arr[:, j] = np.interp(t_u, t_u[m], arr[m, j])

    eval_mask = valid_u.copy()
    if not np.all(valid_u):
        buf = max(1, int(round(2.0 * fs)))
        for bp in np.where(~valid_u)[0]:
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
    cb_kaw_pred = (beta_i * (1.0 + Te_over_Ti)) / (2.0 + beta_i * (1.0 + Te_over_Ti))

    def pcorr(a, b):
        sa, sb = np.std(a), np.std(b)
        return float(np.mean((a - np.mean(a)) * (b - np.mean(b))) / (sa * sb)) if sa > 0 and sb > 0 else 0.0

    def fac_sw_stats(de_f, db_f):
        sw = np.cross(de_f, db_f) / MU_0
        mag = np.linalg.norm(sw, axis=1)
        par = sw[:, 2]
        m = mag > 1e-30
        return (float(np.mean(np.abs(par[m]) / mag[m])),
                float(np.mean((par[m] / mag[m]) ** 2)),
                float(np.mean(np.abs(par[m])) / np.mean(mag[m])),
                float(abs(np.mean(par[m])) / np.mean(mag[m])),
                float(abs(np.mean(par[m])) / max(np.mean(np.abs(par[m])), 1e-30)))

    cutoff_table = []
    fid_series = {}
    nyq = 0.5 * fs
    for fc in cutoffs:
        if fc >= 0.8 * nyq:
            continue
        sos_lp = signal.butter(4, fc / nyq, btype="low", output="sos")
        B_bar = signal.sosfiltfilt(sos_lp, Bu, axis=0)
        E_bar = signal.sosfiltfilt(sos_lp, Eu, axis=0)
        Ep_bar = signal.sosfiltfilt(sos_lp, E_prime, axis=0)
        ne_bar = signal.sosfiltfilt(sos_lp, neu)
        dB = Bu - B_bar
        dE = Eu - E_bar
        dEp = E_prime - Ep_bar
        dne = neu - ne_bar

        S_mean = np.cross(E_bar, B_bar) / MU_0
        S_wave = np.cross(dE, dB) / MU_0
        S_wave_pf = np.cross(dEp, dB) / MU_0
        b_bar = B_bar / np.maximum(np.linalg.norm(B_bar, axis=1, keepdims=True), 1e-12)
        Sw_par = np.sum(S_wave * b_bar, axis=1)
        Sw_perp = np.linalg.norm(S_wave - Sw_par[:, None] * b_bar, axis=1)
        Sw_mag = np.linalg.norm(S_wave, axis=1)
        Sw_pf_mag = np.linalg.norm(S_wave_pf, axis=1)
        Sw_pf_par = np.sum(S_wave_pf * b_bar, axis=1)
        Sm_mag = np.linalg.norm(S_mean, axis=1)

        ref = np.tile(np.array([0.0, 0.0, 1.0]), (len(t_u), 1))
        ref[np.abs(b_bar[:, 2]) > 0.9] = np.array([1.0, 0.0, 0.0])
        e1 = np.cross(ref, b_bar)
        e1 /= np.maximum(np.linalg.norm(e1, axis=1, keepdims=True), 1e-12)
        e2 = np.cross(b_bar, e1)

        dE_fac = np.column_stack([np.sum(dE * e1, axis=1), np.sum(dE * e2, axis=1), np.sum(dE * b_bar, axis=1)])[eval_mask]
        dEp_fac = np.column_stack([np.sum(dEp * e1, axis=1), np.sum(dEp * e2, axis=1), np.sum(dEp * b_bar, axis=1)])[eval_mask]
        dB_fac = np.column_stack([np.sum(dB * e1, axis=1), np.sum(dB * e2, axis=1), np.sum(dB * b_bar, axis=1)])[eval_mask]
        dne_v = dne[eval_mask]

        obs_st = fac_sw_stats(dE_fac, dB_fac)
        nv = len(dE_fac)
        shifts = np.linspace(max(1, nv // 6), max(2, 5 * nv // 6), 10, dtype=int)
        surs = [fac_sw_stats(np.roll(dE_fac, sh, axis=0), dB_fac) for sh in shifts]
        sur_st = tuple(float(np.mean([x[i] for x in surs])) for i in range(5))

        dE_perp_rms = float(np.sqrt(np.mean(dE_fac[:, 0]**2 + dE_fac[:, 1]**2)))
        dEp_perp_rms = float(np.sqrt(np.mean(dEp_fac[:, 0]**2 + dEp_fac[:, 1]**2)))
        dE_par_rms = float(np.sqrt(np.mean(dE_fac[:, 2]**2)))
        dB_perp_rms = float(np.sqrt(np.mean(dB_fac[:, 0]**2 + dB_fac[:, 1]**2)))
        dB_par_rms = float(np.sqrt(np.mean(dB_fac[:, 2]**2)))

        R_sc = (dE_perp_rms / max(dB_perp_rms, 1e-15)) / max(vA, 1.0)
        R_pf = (dEp_perp_rms / max(dB_perp_rms, 1e-15)) / max(vA, 1.0)
        r_sc = 0.5 * (pcorr(dE_fac[:, 0], dB_fac[:, 1]) + pcorr(dE_fac[:, 1], -dB_fac[:, 0]))
        r_pf = 0.5 * (pcorr(dEp_fac[:, 0], dB_fac[:, 1]) + pcorr(dEp_fac[:, 1], -dB_fac[:, 0]))

        # Cross-spectral coherence, phase, and magnetic ellipticity in [fc, min(0.5, 0.4*fs)]
        nps = min(256, max(32, nv // 4))
        fw, P12 = signal.csd(dEp_fac[:, 0], dB_fac[:, 1], fs=fs, nperseg=nps)
        _, P11 = signal.welch(dEp_fac[:, 0], fs=fs, nperseg=nps)
        _, P22 = signal.welch(dB_fac[:, 1], fs=fs, nperseg=nps)
        _, Q21 = signal.csd(dEp_fac[:, 1], -dB_fac[:, 0], fs=fs, nperseg=nps)
        _, Q11 = signal.welch(dEp_fac[:, 1], fs=fs, nperseg=nps)
        _, Q22 = signal.welch(-dB_fac[:, 0], fs=fs, nperseg=nps)
        _, Ssc12 = signal.coherence(dE_fac[:, 0], dB_fac[:, 1], fs=fs, nperseg=nps)
        _, Ssc21 = signal.coherence(dE_fac[:, 1], -dB_fac[:, 0], fs=fs, nperseg=nps)
        _, B12 = signal.csd(dB_fac[:, 0], dB_fac[:, 1], fs=fs, nperseg=nps)
        _, B11 = signal.welch(dB_fac[:, 0], fs=fs, nperseg=nps)
        _, B22 = signal.welch(dB_fac[:, 1], fs=fs, nperseg=nps)
        fb = (fw >= fc) & (fw <= min(0.5, 0.4 * fs))
        if np.any(fb):
            coh_sc = float(0.5 * (np.mean(Ssc12[fb]) + np.mean(Ssc21[fb])))
            coh_pf = float(0.5 * (np.mean(np.abs(P12[fb])**2 / np.maximum(P11[fb] * P22[fb], 1e-30)) +
                                  np.mean(np.abs(Q21[fb])**2 / np.maximum(Q11[fb] * Q22[fb], 1e-30))))
            phi_deg = float(np.rad2deg(np.angle(np.sum(P12[fb] + Q21[fb]))))
            ellip = float(np.mean(2.0 * np.imag(B12[fb]) / np.maximum(B11[fb] + B22[fb], 1e-30)))
        else:
            coh_sc = coh_pf = phi_deg = ellip = None

        # Sliding 10 s, 20 s, and 40 s coherent propagating wave-packet searches (plasma rest frame)
        sw_pf_v_par = Sw_pf_par[eval_mask]
        sw_pf_v_mag = Sw_pf_mag[eval_mask]
        pkt_fracs = {}
        for wsec in (10, 20, 40):
            wlen = max(16, int(round(wsec * fs)))
            step = max(4, wlen // 4)
            n_win, n_pkt = 0, 0
            for s0 in range(0, nv - wlen + 1, step):
                sl = slice(s0, s0 + wlen)
                n_win += 1
                nf = abs(float(np.mean(sw_pf_v_par[sl]))) / max(float(np.mean(sw_pf_v_mag[sl])), 1e-30)
                rw = 0.5 * (pcorr(dEp_fac[sl, 0], dB_fac[sl, 1]) + pcorr(dEp_fac[sl, 1], -dB_fac[sl, 0]))
                if nf > 0.5 and abs(rw) > 0.6:
                    n_pkt += 1
            pkt_fracs[wsec] = n_pkt / max(n_win, 1)

        Sw_mean_v = float(np.mean(Sw_mag[eval_mask]))
        Sw_pf_mean_v = float(np.mean(Sw_pf_mag[eval_mask]))
        Swp_abs_v = float(np.mean(np.abs(Sw_par[eval_mask])))
        Swp_net_v = float(np.mean(Sw_par[eval_mask]))

        row = {
            "f_c_Hz": fc,
            "S_tot_mean_mWm2": round(Stot_mean_valid * 1e3, 5),
            "S_mean_mean_mWm2": round(float(np.mean(Sm_mag[eval_mask])) * 1e3, 5),
            "S_wave_mean_mWm2": round(Sw_mean_v * 1e3, 5),
            "S_wave_pf_mean_mWm2": round(Sw_pf_mean_v * 1e3, 5),
            "S_wave_pf_over_sc": round(Sw_pf_mean_v / max(Sw_mean_v, 1e-30), 4),
            "S_wave_par_abs_mWm2": round(Swp_abs_v * 1e3, 5),
            "S_wave_par_net_mWm2": round(Swp_net_v * 1e3, 5),
            "S_wave_perp_mWm2": round(float(np.mean(Sw_perp[eval_mask])) * 1e3, 5),
            "frac_wave_of_Stot": round(Sw_mean_v / max(Stot_mean_valid, 1e-30), 4),
            "frac_par_of_Swave_ratio_of_means": round(obs_st[2], 4),
            "frac_par_surrogate_ratio_of_means": round(sur_st[2], 4),
            "mean_abs_cos_obs": round(obs_st[0], 4),
            "mean_abs_cos_surrogate": round(sur_st[0], 4),
            "mean_cos2_obs": round(obs_st[1], 4),
            "mean_cos2_surrogate": round(sur_st[1], 4),
            "net_par_over_Swave_obs": round(obs_st[3], 4),
            "net_par_over_Swave_surrogate": round(sur_st[3], 4),
            "net_par_over_abs_par_obs": round(obs_st[4], 4),
            "coherent_packet_frac_10s": round(pkt_fracs[10], 4),
            "coherent_packet_frac_20s": round(pkt_fracs[20], 4),
            "coherent_packet_frac_40s": round(pkt_fracs[40], 4),
            "dE_perp_sc_mVm": round(dE_perp_rms * 1e3, 4),
            "dE_perp_pf_mVm": round(dEp_perp_rms * 1e3, 4),
            "dB_perp_nT": round(dB_perp_rms * 1e9, 4),
            "E_over_BvA_sc": round(R_sc, 3),
            "E_over_BvA_pf": round(R_pf, 3),
            "corr_dEperp_dBperp_sc": round(r_sc, 4),
            "corr_dEperp_dBperp_pf": round(r_pf, 4),
            "coherence_dEperp_dBperp_sc": round(coh_sc, 4) if coh_sc is not None else None,
            "coherence_dEperp_dBperp_pf": round(coh_pf, 4) if coh_pf is not None else None,
            "cross_phase_pf_deg": round(phi_deg, 1) if phi_deg is not None else None,
            "magnetic_compressibility_obs": round((dB_par_rms**2) / max(dB_perp_rms**2, 1e-30), 4),
            "magnetic_compressibility_KAW_pred": round(cb_kaw_pred, 4),
            "corr_dne_dBpar": round(pcorr(dne_v, dB_fac[:, 2]), 4),
            "magnetic_ellipticity_perp": round(ellip, 4) if ellip is not None else None,
            "dE_par_over_dE_perp": round(dE_par_rms / max(dE_perp_rms, 1e-15), 4),
        }
        cutoff_table.append(row)
        if abs(fc - 0.05) < 1e-6:
            dEp_perp_ts = np.linalg.norm(dEp - np.sum(dEp * b_bar, axis=1, keepdims=True) * b_bar, axis=1)
            fid_series = {
                "t_u": t_u,
                "eval_mask": eval_mask,
                "S_tot_mag": np.where(eval_mask, S_tot_mag, np.nan),
                "S_tot_x": np.where(eval_mask, S_tot[:, 0], np.nan),
                "S_wave_mag": np.where(eval_mask, Sw_mag, np.nan),
                "S_wave_pf_mag": np.where(eval_mask, Sw_pf_mag, np.nan),
                "S_wave_par": np.where(eval_mask, Sw_par, np.nan),
                "S_wave_par_abs": np.where(eval_mask, np.abs(Sw_par), np.nan),
                "dEp_perp_mVm": np.where(eval_mask, dEp_perp_ts * 1e3, np.nan),
            }

    return {
        "fs_Hz": round(fs, 2),
        "n_valid_eval_pts": int(np.sum(eval_mask)),
        "beta_i": round(beta_i, 3),
        "isotropic_3D_null_reference": {"mean_abs_cos": 0.5, "mean_cos2": 0.3333},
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


def bin_highrate_to_tI(tI, t_hr, arr_hr, eval_mask):
    """Bin-average valid high-rate Poynting samples inside each ion-cadence bin around tI."""
    out = np.full(len(tI), np.nan)
    if len(tI) < 2 or len(t_hr) == 0:
        return out
    edges = np.empty(len(tI) + 1)
    edges[1:-1] = 0.5 * (tI[:-1] + tI[1:])
    edges[0] = tI[0] - 0.5 * (tI[1] - tI[0])
    edges[-1] = tI[-1] + 0.5 * (tI[-1] - tI[-2])
    vm = eval_mask & np.isfinite(arr_hr)
    tv, av = t_hr[vm], arr_hr[vm]
    if len(tv) == 0:
        return out
    idx = np.searchsorted(edges, tv) - 1
    good = (idx >= 0) & (idx < len(tI))
    idx, av = idx[good], av[good]
    sums = np.bincount(idx, weights=av, minlength=len(tI))
    cnts = np.bincount(idx, minlength=len(tI))
    ok = cnts > 0
    out[ok] = sums[ok] / cnts[ok]
    return out


def compute_subset_budget(mask, Ki, Hi, He, Qnt, Sm_i, Kix, Hix, Hex, Qntx, Sx_i, ui_i, ue_i):
    n = int(np.sum(mask))
    if n < 5:
        return None
    k = float(np.nanmean(Ki[mask]))
    hi = float(np.nanmean(Hi[mask]))
    he = float(np.nanmean(He[mask]))
    q = float(np.nanmean(Qnt[mask]))
    mS = mask & np.isfinite(Sm_i)
    nS = int(np.sum(mS))
    s = float(np.mean(Sm_i[mS])) if nS >= 3 else None
    sx = float(np.mean(Sx_i[mS])) if nS >= 3 else None
    tot = max(k + hi + he + q + (s if s is not None else 0.0), 1e-30)
    kx = float(np.nanmean(Kix[mask]))
    hix = float(np.nanmean(Hix[mask]))
    hex_ = float(np.nanmean(Hex[mask]))
    qx = float(np.nanmean(Qntx[mask]))
    tot_x = kx + hix + hex_ + qx + (sx if sx is not None else 0.0)
    return {
        "n_samples": n,
        "n_valid_S_samples": nS,
        "signed_X_flux_mWm2": {
            "K_i_x": round(kx, 5), "H_i_x": round(hix, 5), "H_e_x": round(hex_, 5),
            "Q_nt_x": round(qx, 5), "S_tot_x": round(sx, 5) if sx is not None else None,
            "F_tot_x": round(tot_x, 5),
        },
        "unsigned_flux_mWm2": {
            "K_i": round(k, 5), "H_i": round(hi, 5), "H_e": round(he, 5),
            "Q_nt": round(q, 5), "S_tot": round(s, 5) if s is not None else None,
        },
        "flux_shares": {
            "frac_K_i": round(k / tot, 4), "frac_H_i": round(hi / tot, 4),
            "frac_H_e": round(he / tot, 4), "frac_Q_nt": round(q / tot, 5),
            "frac_S_tot": round(s / tot, 4) if s is not None else None,
        },
        "U_nt_ion_matched_nPa": round(float(np.nanmean(ui_i[mask])) * 1e9, 6),
        "U_nt_elec_matched_nPa": round(float(np.nanmean(ue_i[mask])) * 1e9, 6),
    }


def analyze_event(ev, is_mms):
    nm = ev["name"]
    npz_path = ensure_mms_npz(ev) if is_mms else ensure_themis_npz(ev)
    d = np.load(npz_path)

    if is_mms:
        pos_RE = np.nanmean(d["R_gsm_km"], axis=0) / R_E_KM
        tI, ni, vi = d["tI"], d["ni_cm3"] * 1e6, d["vi_gse_kms"] * 1e3
        Ti = (d["Ti_para_eV"] + 2.0 * d["Ti_perp_eV"]) / 3.0
        tEm, ne, ve = d["tEm"], d["ne_cm3"] * 1e6, d["ve_gse_kms"] * 1e3
        Te = (d["Te_para_eV"] + 2.0 * d["Te_perp_eV"]) / 3.0
        tB, B = d["tB"], d["B_gse_nT"] * 1e-9
        tE, E = d["tEdp"], d["E_gse_mVm"] * 1e-3
    else:
        pos_RE = np.nanmean(d["R_gsm_RE"], axis=0) * (R_E_WGS84_KM / R_E_KM)
        tI, ni, vi = d["tI"], d["ni_cm3"] * 1e6, d["vi_gsm_kms"] * 1e3
        Ti = np.nanmean(d["Ti3_eV"], axis=1)
        tEm, ne, ve = d["tEm"], d["ne_cm3"] * 1e6, d["ve_gsm_kms"] * 1e3
        Te = np.nanmean(d["Te3_eV"], axis=1)
        tB, B = d["tB"], d["B_gsm_nT"] * 1e-9
        tE, E = d["tE"], d["E_gsm_mVm"] * 1e-3

    ni[(ni <= 0) | (ni > 50e6)] = np.nan; Ti[(Ti <= 0) | (Ti > 1e5)] = np.nan
    vi[np.linalg.norm(vi, axis=1) > 4.0e6] = np.nan
    ne[(ne <= 0) | (ne > 50e6)] = np.nan; Te[(Te <= 0) | (Te > 1e5)] = np.nan
    ve[np.linalg.norm(ve, axis=1) > 2.5e7] = np.nan
    B[np.linalg.norm(B, axis=1) > 300e-9] = np.nan
    E[np.linalg.norm(E, axis=1) > 0.5] = np.nan

    def get_nt_on_tI(ion_lo, ion_hi, e_lo, e_hi, method="plaw"):
        if is_mms:
            if not ev["has_feeps"]:
                return np.zeros(len(tI)), np.zeros(len(tI)), np.zeros(len(tI))
            tsi, _, ui = integrate_mms_feeps(d, False, ion_lo, ion_hi, method=method)
            tse, n_e, ue = integrate_mms_feeps(d, True, e_lo, e_hi, method=method)
        else:
            tsi, _, ui = integrate_themis_sst(d, "psif", M_P, ion_lo, ion_hi, method=method)
            etag = "pseb" if len(d["t_pseb"]) >= 5 else "psef"
            tse, n_e, ue = integrate_themis_sst(d, etag, M_E, e_lo, e_hi, method=method)
        ui_i = np.nan_to_num(interp_clean(tI, tsi, ui), nan=0.0) if len(tsi) >= 2 and np.any(np.isfinite(ui)) else np.zeros(len(tI))
        ue_i = np.nan_to_num(interp_clean(tI, tse, ue), nan=0.0) if len(tse) >= 2 and np.any(np.isfinite(ue)) else np.zeros(len(tI))
        ne_nt = np.nan_to_num(interp_clean(tI, tse, n_e), nan=0.0) if len(tse) >= 2 and np.any(np.isfinite(n_e)) else np.zeros(len(tI))
        return ui_i, ue_i, ne_nt

    # Primary strictly-matched unbiased piecewise power-law integral: ions [77, 300] keV, electrons [60, 300] keV
    ui_m, ue_m, ne_nt_m = get_nt_on_tI(MATCH_ION_LO, MATCH_ION_HI, MATCH_ELEC_LO, MATCH_ELEC_HI, method="plaw")
    band_defs = {
        "plaw_i77_e60": (77.0, 300.0, 60.0, 300.0, "plaw"),
        "trap_i77_e60": (77.0, 300.0, 60.0, 300.0, "trap"),
        "plaw_i80_e60": (80.0, 300.0, 60.0, 300.0, "plaw"),
        "plaw_i80_e80": (80.0, 300.0, 80.0, 300.0, "plaw"),
        "disc_i70_e50": (70.0, 320.0, 50.0, 320.0, "disc"),
        "disc_i75_e50": (75.0, 320.0, 50.0, 320.0, "disc"),
    }
    if not is_mms:
        ui_30, ue_30, _ = get_nt_on_tI(30.0, 300.0, 30.0, 300.0, method="plaw")
    else:
        ui_30, ue_30 = None, None

    B_i = interp_clean(tI, tB, B)
    ne_i = interp_clean(tI, tEm, ne)
    Te_i = interp_clean(tI, tEm, Te)
    ve_i = interp_clean(tI, tEm, ve)

    Bmag = np.linalg.norm(B_i, axis=1)
    B0_rms = float(np.sqrt(np.nanmean(Bmag**2)))
    n0 = float(np.nanmedian(ni))
    Ti0 = float(np.nanmedian(Ti))
    Te0 = float(np.nanmedian(Te))
    vA = B0_rms / np.sqrt(MU_0 * max(n0, 1e3) * M_P)
    beta_i = 2.0 * MU_0 * n0 * Ti0 * E_CHG / max(B0_rms**2, 1e-24)
    Te_over_Ti = Te0 / max(Ti0, 1.0)

    vi_mag = np.linalg.norm(vi, axis=1)
    ve_mag = np.linalg.norm(ve_i, axis=1)
    U_bulk = 0.5 * ni * M_P * vi_mag**2
    U_thi = 1.5 * ni * Ti * E_CHG
    U_the = 1.5 * ne_i * Te_i * E_CHG
    U_B = Bmag**2 / (2.0 * MU_0)

    Ki_ts = U_bulk * vi_mag * 1e3
    Hi_ts = (5.0 / 3.0) * U_thi * vi_mag * 1e3
    He_ts = (5.0 / 3.0) * U_the * ve_mag * 1e3
    Qnti_ts = (5.0 / 3.0) * ui_m * vi_mag * 1e3
    Qnte_ts = (5.0 / 3.0) * ue_m * vi_mag * 1e3
    Qnt_ts = Qnti_ts + Qnte_ts
    Ki_x = U_bulk * vi[:, 0] * 1e3
    Hi_x = (5.0 / 3.0) * U_thi * vi[:, 0] * 1e3
    He_x = (5.0 / 3.0) * U_the * ve_i[:, 0] * 1e3
    Qnt_x = (5.0 / 3.0) * (ui_m + ue_m) * vi[:, 0] * 1e3

    if is_mms:
        B_on_E = interp_clean(tE, tB, B)
        vi_on_E = interp_clean(tE, tI, vi)
        ne_on_E = interp_clean(tE, tEm, ne)
        poynt = poynting_fluctuation_diagnostics(tE, B_on_E, E, vi_on_E, ne_on_E, vA, beta_i, Te_over_Ti)
    else:
        E_on_B = interp_clean(tB, tE, E)
        Bmag_B = np.linalg.norm(B, axis=1)
        bad_dot0 = (np.abs(B[:, 2]) / np.maximum(Bmag_B, 1e-12) < 0.25) | (np.linalg.norm(E_on_B, axis=1) > 0.05)
        frac_efi_good = float(np.mean(~bad_dot0))
        if np.sum(~bad_dot0) >= 64:
            E_on_B[bad_dot0] = np.nan
        vi_on_B = interp_clean(tB, tI, vi)
        ne_on_B = interp_clean(tB, tEm, ne)
        poynt = poynting_fluctuation_diagnostics(tB, B, E_on_B, vi_on_B, ne_on_B, vA, beta_i, Te_over_Ti, valid_E_src=(~bad_dot0))
        if poynt:
            poynt["themis_efi_dot0_good_frac"] = round(frac_efi_good, 3)

    S_tot_mW = poynt["method_A_frozen_in"]["S_tot_mean_mWm2"] if poynt else 0.0
    S_tot_x_mW = poynt["method_A_frozen_in"]["S_tot_x_mean_mWm2"] if poynt else 0.0
    S_wave_fid = [r for r in poynt["method_B_cutoffs"] if abs(r["f_c_Hz"] - 0.05) < 1e-6][0] if poynt else {}

    K_mW = float(np.nanmean(Ki_ts))
    Hi_mW = float(np.nanmean(Hi_ts))
    He_mW = float(np.nanmean(He_ts))
    Qnti_mW = float(np.nanmean(Qnti_ts))
    Qnte_mW = float(np.nanmean(Qnte_ts))
    Qnt_mW = float(np.nanmean(Qnt_ts))
    F_sum = max(K_mW + Hi_mW + He_mW + Qnt_mW + S_tot_mW, 1e-30)

    band_sens = {}
    for bname, (ilo, ihi, elo, ehi, meth) in band_defs.items():
        bi, be, _ = get_nt_on_tI(ilo, ihi, elo, ehi, method=meth)
        q_b = float(np.nanmean((5.0 / 3.0) * (bi + be) * vi_mag * 1e3))
        f_b = q_b / max(K_mW + Hi_mW + He_mW + q_b + S_tot_mW, 1e-30)
        band_sens[bname] = {
            "U_nt_ion_nPa": round(float(np.mean(bi)) * 1e9, 6),
            "U_nt_elec_nPa": round(float(np.mean(be)) * 1e9, 6),
            "Q_nt_mWm2": round(q_b, 5),
            "frac_Q_nt": round(f_b, 5),
        }
    if not is_mms:
        q_30 = float(np.nanmean((5.0 / 3.0) * (ui_30 + ue_30) * vi_mag * 1e3))
        band_sens["themis_only_30_300_plaw"] = {
            "U_nt_ion_nPa": round(float(np.mean(ui_30)) * 1e9, 6),
            "U_nt_elec_nPa": round(float(np.mean(ue_30)) * 1e9, 6),
            "Q_nt_mWm2": round(q_30, 5),
            "frac_Q_nt": round(q_30 / max(K_mW + Hi_mW + He_mW + q_30 + S_tot_mW, 1e-30), 5),
        }
        ui_sub, ue_sub, _ = get_nt_on_tI(34.0, MATCH_ION_LO, 31.0, MATCH_ELEC_LO, method="plaw")
        ui_sub_nPa, ue_sub_nPa = float(np.mean(ui_sub)) * 1e9, float(np.mean(ue_sub)) * 1e9
        ui_m_nPa, ue_m_nPa = float(np.mean(ui_m)) * 1e9, float(np.mean(ue_m)) * 1e9
        band_sens["themis_subband_below_matched"] = {
            "U_nt_ion_34_77_nPa": round(ui_sub_nPa, 6),
            "frac_ion_34_300_below_77keV": round(ui_sub_nPa / max(ui_sub_nPa + ui_m_nPa, 1e-12), 4),
            "U_nt_elec_31_60_nPa": round(ue_sub_nPa, 6),
            "frac_elec_31_300_below_60keV": round(ue_sub_nPa / max(ue_sub_nPa + ue_m_nPa, 1e-12), 4),
        }

    vx_kms = vi[:, 0] * 1e-3
    fin_v = np.isfinite(vx_kms)
    frac_E = float(np.mean(vx_kms[fin_v] > 0))
    vx_med = float(np.nanmedian(vx_kms))
    vx_mean = float(np.nanmean(vx_kms))
    Hi_x_mean = float(np.nanmean(Hi_x))
    if frac_E == 0.0:
        dir_class = "tailward_100pct"
    elif frac_E < 0.05:
        dir_class = "tailward_fast_97pct"
    elif Hi_x_mean < 0.0:
        dir_class = "mixed_net_tailward"
    else:
        dir_class = "net_earthward"

    fid = poynt["_fid"] if poynt else {}
    Sm_at_i = bin_highrate_to_tI(tI, fid["t_u"], fid["S_tot_mag"] * 1e3, fid["eval_mask"]) if fid else np.full(len(tI), np.nan)
    Sx_at_i = bin_highrate_to_tI(tI, fid["t_u"], fid["S_tot_x"] * 1e3, fid["eval_mask"]) if fid else np.full(len(tI), np.nan)
    bud_E = compute_subset_budget(fin_v & (vx_kms > 0), Ki_ts, Hi_ts, He_ts, Qnt_ts, Sm_at_i, Ki_x, Hi_x, He_x, Qnt_x, Sx_at_i, ui_m, ue_m)
    bud_T = compute_subset_budget(fin_v & (vx_kms < 0), Ki_ts, Hi_ts, He_ts, Qnt_ts, Sm_at_i, Ki_x, Hi_x, He_x, Qnt_x, Sx_at_i, ui_m, ue_m)

    temporal_profile = None
    if not is_mms:
        Bz_sm = signal.medfilt(np.nan_to_num(B_i[:, 2], nan=0.0), kernel_size=3)
        dBz = np.gradient(Bz_sm, np.median(np.diff(tI)))
        i_df = int(np.argmax(dBz[5:-5]) + 5) if len(dBz) > 15 else len(dBz) // 2
        t_df = tI[i_df]
        rel_t = tI - t_df
        t_fid = fid.get("t_u", np.array([]))
        rel_t_fid = t_fid - t_df if len(t_fid) > 0 else np.array([])
        temporal_profile = []
        for tlo, thi, lab in [(-300, -60, "pre_front"), (-60, 0, "approach"), (0, 60, "DF_front"), (60, 240, "turbulent_wake"), (240, 600, "recovery")]:
            m = (rel_t >= tlo) & (rel_t < thi)
            if np.sum(m) < 3:
                continue
            km, him, hem, qntm = float(np.nanmean(Ki_ts[m])), float(np.nanmean(Hi_ts[m])), float(np.nanmean(He_ts[m])), float(np.nanmean(Qnt_ts[m]))
            mf = (rel_t_fid >= tlo) & (rel_t_fid < thi) & fid["eval_mask"] if len(t_fid) > 0 else np.array([], dtype=bool)
            n_efi_valid = int(np.sum(mf))
            if n_efi_valid >= 8:
                sm = float(np.nanmean(fid["S_tot_mag"][mf])) * 1e3
                swm = float(np.nanmean(fid["S_wave_mag"][mf])) * 1e3
                swpf = float(np.nanmean(fid["S_wave_pf_mag"][mf])) * 1e3
                swp_abs = float(np.nanmean(fid["S_wave_par_abs"][mf])) * 1e3
                swp_net = float(np.nanmean(fid["S_wave_par"][mf])) * 1e3
                dep_rms = float(np.sqrt(np.nanmean(fid["dEp_perp_mVm"][mf]**2)))
                net_over_sw = abs(swp_net) / max(swm, 1e-30)
                totf = max(km + him + hem + qntm + sm, 1e-30)
                f_s = round(sm / totf, 4)
            else:
                sm = swm = swpf = swp_abs = swp_net = dep_rms = net_over_sw = f_s = None
                totf = max(km + him + hem + qntm, 1e-30)
            temporal_profile.append({
                "phase": lab, "t_rel_s": [tlo, thi], "n_pts": int(np.sum(m)), "n_efi_valid": n_efi_valid,
                "Bz_nT": round(float(np.nanmean(B_i[m, 2])) * 1e9, 2),
                "vx_km_s": round(float(np.nanmean(vx_kms[m])), 1),
                "U_nt_elec_60_300_plaw_nPa": round(float(np.nanmean(ue_m[m])) * 1e9, 5),
                "U_nt_ion_77_300_plaw_nPa": round(float(np.nanmean(ui_m[m])) * 1e9, 5),
                "U_nt_elec_30_300_themis_only_nPa": round(float(np.nanmean(ue_30[m])) * 1e9, 5),
                "U_nt_ion_30_300_themis_only_nPa": round(float(np.nanmean(ui_30[m])) * 1e9, 5),
                "frac_K_i": round(km / totf, 4), "frac_H_i": round(him / totf, 4),
                "frac_H_e": round(hem / totf, 4), "frac_Q_nt_matched": round(qntm / totf, 5), "frac_S_tot": f_s,
                "S_wave_mWm2": round(swm, 5) if swm is not None else None,
                "S_wave_pf_mWm2": round(swpf, 5) if swpf is not None else None,
                "S_wave_par_abs_mWm2": round(swp_abs, 5) if swp_abs is not None else None,
                "S_wave_par_net_mWm2": round(swp_net, 5) if swp_net is not None else None,
                "net_par_over_Swave": round(net_over_sw, 4) if net_over_sw is not None else None,
                "dE_perp_pf_rms_mVm": round(dep_rms, 3) if dep_rms is not None else None,
            })

    res = {
        "event": nm,
        "mission": "MMS" if is_mms else "THEMIS",
        "X_GSM_RE": round(float(pos_RE[0]), 2),
        "Y_GSM_RE": round(float(pos_RE[1]), 2),
        "Z_GSM_RE": round(float(pos_RE[2]), 2),
        "R_xy_RE": round(float(np.hypot(pos_RE[0], pos_RE[1])), 2),
        "B0_rms_nT": round(B0_rms * 1e9, 2),
        "Bz_mean_nT": round(float(np.nanmean(B_i[:, 2])) * 1e9, 2),
        "Bz_over_Btot": round(float(np.nanmean(np.abs(B_i[:, 2]) / np.maximum(Bmag, 1e-12))), 3),
        "n0_cm3": round(n0 * 1e-6, 4),
        "Ti_eV": round(Ti0, 1),
        "Te_eV": round(Te0, 1),
        "beta_i": round(beta_i, 3),
        "vA_km_s": round(vA * 1e-3, 1),
        "flow_direction": {
            "class": dir_class,
            "vx_median_km_s": round(vx_med, 1),
            "vx_mean_km_s": round(vx_mean, 1),
            "vx_p05_km_s": round(float(np.nanpercentile(vx_kms, 5)), 1),
            "vx_p95_km_s": round(float(np.nanpercentile(vx_kms, 95)), 1),
            "vx_abs_p95_km_s": round(float(np.nanpercentile(np.abs(vx_kms), 95)), 1),
            "frac_samples_earthward": round(frac_E, 4),
            "n_earthward": int(np.sum(fin_v & (vx_kms > 0))),
            "n_tailward": int(np.sum(fin_v & (vx_kms < 0))),
        },
        "vi_mean_over_vA": round(float(np.nanmean(vi_mag)) / max(vA, 1.0), 3),
        "matched_energy_bounds_keV": {"ions": [MATCH_ION_LO, MATCH_ION_HI], "electrons": [MATCH_ELEC_LO, MATCH_ELEC_HI], "quadrature": "piecewise_powerlaw_GL8"},
        "energy_density_nPa": {
            "U_bulk": round(float(np.nanmean(U_bulk)) * 1e9, 5),
            "U_thi": round(float(np.nanmean(U_thi)) * 1e9, 5),
            "U_the": round(float(np.nanmean(U_the)) * 1e9, 5),
            "U_nt_elec_matched_60_300": round(float(np.nanmean(ue_m)) * 1e9, 6),
            "U_nt_ion_matched_77_300": round(float(np.nanmean(ui_m)) * 1e9, 6),
            "U_B": round(float(np.nanmean(U_B)) * 1e9, 5),
            "n_nt_elec_matched_cm3": round(float(np.nanmean(ne_nt_m)) * 1e-6, 6),
        },
        "energy_flux_mWm2": {
            "K_i": round(K_mW, 5), "H_i": round(Hi_mW, 5), "H_e": round(He_mW, 5),
            "Q_nt_i_matched": round(Qnti_mW, 5), "Q_nt_e_matched": round(Qnte_mW, 5),
            "Q_nt_matched": round(Qnt_mW, 5), "S_tot": round(S_tot_mW, 5),
            "S_wave_0p05": S_wave_fid.get("S_wave_mean_mWm2", 0.0),
            "S_wave_pf_0p05": S_wave_fid.get("S_wave_pf_mean_mWm2", 0.0),
            "S_wave_par_abs_0p05": S_wave_fid.get("S_wave_par_abs_mWm2", 0.0),
            "S_wave_par_net_0p05": S_wave_fid.get("S_wave_par_net_mWm2", 0.0),
            "K_i_x": round(float(np.nanmean(Ki_x)), 5),
            "H_i_x": round(Hi_x_mean, 5),
            "H_e_x": round(float(np.nanmean(He_x)), 5),
            "Q_nt_x_matched": round(float(np.nanmean(Qnt_x)), 5),
            "S_tot_x": round(S_tot_x_mW, 5),
            "F_tot_x": round(float(np.nanmean(Ki_x)) + Hi_x_mean + float(np.nanmean(He_x)) + float(np.nanmean(Qnt_x)) + S_tot_x_mW, 5),
        },
        "flux_shares": {
            "frac_K_i": round(K_mW / F_sum, 4),
            "frac_H_i": round(Hi_mW / F_sum, 4),
            "frac_H_e": round(He_mW / F_sum, 4),
            "frac_Q_nt_matched": round(Qnt_mW / F_sum, 5),
            "frac_S_tot": round(S_tot_mW / F_sum, 4),
        },
        "earthward_only_budget": bud_E,
        "tailward_only_budget": bud_T,
        "suprathermal_band_sensitivity": band_sens,
        "poynting": {k: v for k, v in poynt.items() if k != "_fid"} if poynt else {},
    }
    if is_mms and ev["has_feeps"]:
        _, _, ui_all = integrate_mms_feeps(d, False, MATCH_ION_LO, MATCH_ION_HI, method="plaw", all_clean_eyes=True)
        _, _, ue_all = integrate_mms_feeps(d, True, MATCH_ELEC_LO, MATCH_ELEC_HI, method="plaw", all_clean_eyes=True)
        res["mms_all_clean_eyes_nPa"] = {
            "U_nt_ion_77_300_plaw": round(float(np.nanmean(ui_all)) * 1e9, 6),
            "U_nt_elec_60_300_plaw": round(float(np.nanmean(ue_all)) * 1e9, 6),
        }
    if not is_mms:
        res["conjunction"] = ev["conj"]
        res["t_DF_unix"] = round(float(t_df), 2)
        res["t_DF_utc"] = dt.datetime.fromtimestamp(float(t_df), tz=dt.timezone.utc).strftime("%H:%M:%S")
        res["energy_density_nPa"]["U_nt_elec_30_300_themis_only"] = round(float(np.nanmean(ue_30)) * 1e9, 6)
        res["energy_density_nPa"]["U_nt_ion_30_300_themis_only"] = round(float(np.nanmean(ui_30)) * 1e9, 6)
        res["temporal_epoch"] = temporal_profile

    print(f"  {nm:13s} {res['mission']:6s} X={res['X_GSM_RE']:6.2f} | vx_med={vx_med:6.1f} (%E={100*frac_E:4.0f}%) | "
          f"H_ix={Hi_x_mean:+7.4f} | fKi/Hi/He/Qm/S={res['flux_shares']['frac_K_i']:.3f}/{res['flux_shares']['frac_H_i']:.3f}/"
          f"{res['flux_shares']['frac_H_e']:.3f}/{res['flux_shares']['frac_Q_nt_matched']:.4f}/{res['flux_shares']['frac_S_tot']:.3f} | "
          f"pkt20s={100*S_wave_fid.get('coherent_packet_frac_20s',0):4.1f}% cohPF={S_wave_fid.get('coherence_dEperp_dBperp_pf',0):.3f}", flush=True)
    return res


def bootstrap_ci(vals, n_boot=1000, seed=42):
    arr = np.asarray([v for v in vals if v is not None and np.isfinite(v)], dtype=np.float64)
    if len(arr) == 0:
        return [None, None, None]
    rng = np.random.default_rng(seed)
    means = [float(np.mean(rng.choice(arr, size=len(arr), replace=True))) for _ in range(n_boot)]
    return [round(float(np.mean(arr)), 5), round(float(np.percentile(means, 2.5)), 5), round(float(np.percentile(means, 97.5)), 5)]


def summarize_group(sub, subset_key=None):
    def get_fs(r, k):
        if subset_key is None:
            return r["flux_shares"][k]
        d = r.get(subset_key)
        if d is None:
            return None
        k2 = "frac_Q_nt" if k == "frac_Q_nt_matched" else k
        return d["flux_shares"].get(k2)

    def get_sx(r, k):
        if subset_key is None:
            return r["energy_flux_mWm2"][k]
        d = r.get(subset_key)
        if d is None:
            return None
        k2 = "Q_nt_x" if k == "Q_nt_x_matched" else k
        return d["signed_X_flux_mWm2"].get(k2)

    def get_u(r, sp_key):
        if subset_key is None:
            val = r["energy_density_nPa"][sp_key]
            return val if val > 0 else None
        d = r.get(subset_key)
        if d is None:
            return None
        k2 = "U_nt_ion_matched_nPa" if "ion" in sp_key else "U_nt_elec_matched_nPa"
        val = d.get(k2, 0.0)
        return val if val > 0 else None

    def get_c05(r, k):
        for c in r["poynting"].get("method_B_cutoffs", []):
            if abs(c["f_c_Hz"] - 0.05) < 1e-6:
                return c.get(k)
        return None

    return {
        "n_events": len(sub),
        "missions": sorted(list(set(r["mission"] for r in sub))),
        "events": [r["event"] for r in sub],
        "X_GSM_range_RE": [min(r["X_GSM_RE"] for r in sub), max(r["X_GSM_RE"] for r in sub)],
        "frac_K_i_mean_CI95": bootstrap_ci([get_fs(r, "frac_K_i") for r in sub]),
        "frac_H_i_mean_CI95": bootstrap_ci([get_fs(r, "frac_H_i") for r in sub]),
        "frac_H_e_mean_CI95": bootstrap_ci([get_fs(r, "frac_H_e") for r in sub]),
        "frac_Q_nt_matched_mean_CI95": bootstrap_ci([get_fs(r, "frac_Q_nt_matched") for r in sub]),
        "frac_S_tot_mean_CI95": bootstrap_ci([get_fs(r, "frac_S_tot") for r in sub]),
        "signed_K_i_x_mean_mWm2": round(float(np.mean([x for x in (get_sx(r, "K_i_x") for r in sub) if x is not None])), 5),
        "signed_H_i_x_mean_mWm2": round(float(np.mean([x for x in (get_sx(r, "H_i_x") for r in sub) if x is not None])), 5),
        "signed_H_e_x_mean_mWm2": round(float(np.mean([x for x in (get_sx(r, "H_e_x") for r in sub) if x is not None])), 5),
        "signed_Q_nt_x_mean_mWm2": round(float(np.mean([x for x in (get_sx(r, "Q_nt_x_matched") for r in sub) if x is not None])), 5),
        "signed_S_tot_x_mean_mWm2": round(float(np.mean([x for x in (get_sx(r, "S_tot_x") for r in sub) if x is not None])), 5),
        "U_nt_ion_matched_77_300_nPa_CI95": bootstrap_ci([get_u(r, "U_nt_ion_matched_77_300") for r in sub]),
        "U_nt_elec_matched_60_300_nPa_CI95": bootstrap_ci([get_u(r, "U_nt_elec_matched_60_300") for r in sub]),
        "Swave_over_Stot_0p05_CI95": bootstrap_ci([get_c05(r, "frac_wave_of_Stot") for r in sub]),
        "Swave_pf_over_sc_0p05": round(float(np.mean([get_c05(r, "S_wave_pf_over_sc") for r in sub])), 4),
        "mean_abs_cos_obs_0p05": round(float(np.mean([get_c05(r, "mean_abs_cos_obs") for r in sub])), 4),
        "mean_abs_cos_surr_0p05": round(float(np.mean([get_c05(r, "mean_abs_cos_surrogate") for r in sub])), 4),
        "net_par_over_Swave_obs_0p05": round(float(np.mean([get_c05(r, "net_par_over_Swave_obs") for r in sub])), 4),
        "coherent_packet_frac_20s_0p05": round(float(np.mean([get_c05(r, "coherent_packet_frac_20s") for r in sub])), 4),
        "coherence_pf_0p05": round(float(np.mean([get_c05(r, "coherence_dEperp_dBperp_pf") for r in sub])), 4),
        "E_over_BvA_pf_0p05": round(float(np.mean([get_c05(r, "E_over_BvA_pf") for r in sub])), 3),
    }


def main():
    print("=== PRIMARY 13 ORIGINAL CROSSINGS ===")
    all_ev = []
    for ev in MMS_EVENTS:
        all_ev.append(analyze_event(ev, is_mms=True))
    for ev in THEMIS_EVENTS:
        all_ev.append(analyze_event(ev, is_mms=False))
    all_ev.sort(key=lambda r: r["X_GSM_RE"])

    print("\n=== SAME-MISSION THEMIS CONJUNCTION EXTENSION (2009-02-27 THB, 2009-03-17 THC) ===")
    ext_ev = [analyze_event(ev, is_mms=False) for ev in THEMIS_CONJ_EXTENSION]
    ext_ev.sort(key=lambda r: r["X_GSM_RE"])

    # Original 13 group summaries
    groups = {
        "MMS_MidTail_All_FullWindow": (
            [r for r in all_ev if r["mission"] == "MMS" and r["X_GSM_RE"] <= -18.5], None),
        "MMS_FastTailward_Exhausts_FullWindow": (
            [r for r in all_ev if r["flow_direction"]["class"] in ("tailward_100pct", "tailward_fast_97pct")], None),
        "MMS_MidTail_Non100pctTailward_FullWindow": (
            [r for r in all_ev if r["mission"] == "MMS" and r["X_GSM_RE"] <= -18.5 and r["flow_direction"]["class"] != "tailward_100pct"], None),
        "MMS_MidTail_EarthwardSamples_vx_gt_0": (
            [r for r in all_ev if r["mission"] == "MMS" and r["X_GSM_RE"] <= -18.5 and r["earthward_only_budget"] is not None], "earthward_only_budget"),
        "THEMIS_Transition_THC_FullWindow": (
            [r for r in all_ev if r["event"] == "THC_20090227"], None),
        "THEMIS_Transition_THC_EarthwardSamples": (
            [r for r in all_ev if r["event"] == "THC_20090227"], "earthward_only_budget"),
        "THEMIS_OuterBraking_FullWindow": (
            [r for r in all_ev if r["mission"] == "THEMIS" and -12.0 < r["X_GSM_RE"] < -10.0], None),
        "THEMIS_OuterBraking_EarthwardSamples": (
            [r for r in all_ev if r["mission"] == "THEMIS" and -12.0 < r["X_GSM_RE"] < -10.0], "earthward_only_budget"),
        "THEMIS_InnerBraking_FullWindow": (
            [r for r in all_ev if r["mission"] == "THEMIS" and r["X_GSM_RE"] >= -10.0], None),
        "THEMIS_InnerBraking_EarthwardSamples": (
            [r for r in all_ev if r["mission"] == "THEMIS" and r["X_GSM_RE"] >= -10.0], "earthward_only_budget"),
        "THEMIS_FlowBraking_All_FullWindow": (
            [r for r in all_ev if r["mission"] == "THEMIS" and r["X_GSM_RE"] > -12.0], None),
        "THEMIS_FlowBraking_All_EarthwardSamples": (
            [r for r in all_ev if r["mission"] == "THEMIS" and r["X_GSM_RE"] > -12.0], "earthward_only_budget"),
    }
    group_summary = {k: summarize_group(sub, sk) for k, (sub, sk) in groups.items()}

    # Cutoff sensitivity summary (original 13 crossings)
    cutoff_groups = [
        ("MMS_MidTail", [r for r in all_ev if r["mission"] == "MMS" and r["X_GSM_RE"] <= -18.5]),
        ("Transition_MixedMission", [r for r in all_ev if -18.5 < r["X_GSM_RE"] <= -12.0]),
        ("THEMIS_FlowBraking", [r for r in all_ev if r["mission"] == "THEMIS" and r["X_GSM_RE"] > -12.0]),
    ]
    cutoff_summary = []
    for zname, sub in cutoff_groups:
        for fc in [0.02, 0.05, 0.10, 0.20]:
            rows_fc = [c for r in sub for c in r["poynting"].get("method_B_cutoffs", []) if abs(c["f_c_Hz"] - fc) < 1e-6]
            if rows_fc:
                cutoff_summary.append({
                    "zone": zname, "f_c_Hz": fc, "n_events": len(rows_fc),
                    "S_wave_mean_mWm2": round(float(np.mean([c["S_wave_mean_mWm2"] for c in rows_fc])), 5),
                    "S_wave_pf_mean_mWm2": round(float(np.mean([c["S_wave_pf_mean_mWm2"] for c in rows_fc])), 5),
                    "S_wave_pf_over_sc": round(float(np.mean([c["S_wave_pf_over_sc"] for c in rows_fc])), 4),
                    "S_wave_par_abs_mWm2": round(float(np.mean([c["S_wave_par_abs_mWm2"] for c in rows_fc])), 5),
                    "S_wave_par_net_abs_mWm2": round(float(np.mean([abs(c["S_wave_par_net_mWm2"]) for c in rows_fc])), 5),
                    "frac_wave_of_Stot": round(float(np.mean([c["frac_wave_of_Stot"] for c in rows_fc])), 4),
                    "mean_abs_cos_obs": round(float(np.mean([c["mean_abs_cos_obs"] for c in rows_fc])), 4),
                    "mean_abs_cos_surr": round(float(np.mean([c["mean_abs_cos_surrogate"] for c in rows_fc])), 4),
                    "frac_par_obs_rm": round(float(np.mean([c["frac_par_of_Swave_ratio_of_means"] for c in rows_fc])), 4),
                    "frac_par_surr_rm": round(float(np.mean([c["frac_par_surrogate_ratio_of_means"] for c in rows_fc])), 4),
                    "net_par_over_Sw_obs": round(float(np.mean([c["net_par_over_Swave_obs"] for c in rows_fc])), 4),
                    "net_par_over_Sw_surr": round(float(np.mean([c["net_par_over_Swave_surrogate"] for c in rows_fc])), 4),
                    "pkt_frac_20s": round(float(np.mean([c["coherent_packet_frac_20s"] for c in rows_fc])), 4),
                    "coh_pf": round(float(np.mean([c["coherence_dEperp_dBperp_pf"] for c in rows_fc if c["coherence_dEperp_dBperp_pf"] is not None])), 4),
                    "E_over_BvA_sc": round(float(np.mean([c["E_over_BvA_sc"] for c in rows_fc])), 3),
                    "E_over_BvA_pf": round(float(np.mean([c["E_over_BvA_pf"] for c in rows_fc])), 3),
                })

    # Matched suprathermal energy-band sensitivity table (original 13 crossings)
    mid_mms = [r for r in all_ev if r["mission"] == "MMS" and r["X_GSM_RE"] <= -18.5]
    mid_mms_E = [r for r in mid_mms if r["flow_direction"]["class"] != "tailward_100pct"]
    brk_thm = [r for r in all_ev if r["mission"] == "THEMIS" and r["X_GSM_RE"] > -12.0]
    thc_ev = [r for r in all_ev if r["event"] == "THC_20090227"][0]

    matched_sens_rows = []
    for bname, desc in [
        ("plaw_i77_e60", "Piecewise power-law [77,300]i / [60,300]e keV (primary, unbiased)"),
        ("trap_i77_e60", "Linear trapezoidal [77,300]i / [60,300]e keV (+21-26% SST bin bias)"),
        ("plaw_i80_e60", "Piecewise power-law [80,300]i / [60,300]e keV"),
        ("plaw_i80_e80", "Piecewise power-law [80,300] keV ions & elec (unified)"),
        ("disc_i70_e50", "Discrete channels >=70 keV ions / >=50 keV elec (<=320 keV)"),
        ("disc_i75_e50", "Discrete channels >=75 keV ions / >=50 keV elec (<=320 keV)"),
    ]:
        m_ui = float(np.mean([r["suprathermal_band_sensitivity"][bname]["U_nt_ion_nPa"] for r in mid_mms]))
        m_ue = float(np.mean([r["suprathermal_band_sensitivity"][bname]["U_nt_elec_nPa"] for r in mid_mms]))
        m_fq = float(np.mean([r["suprathermal_band_sensitivity"][bname]["frac_Q_nt"] for r in mid_mms]))
        me_ui = float(np.mean([r["suprathermal_band_sensitivity"][bname]["U_nt_ion_nPa"] for r in mid_mms_E]))
        me_ue = float(np.mean([r["suprathermal_band_sensitivity"][bname]["U_nt_elec_nPa"] for r in mid_mms_E]))
        me_fq = float(np.mean([r["suprathermal_band_sensitivity"][bname]["frac_Q_nt"] for r in mid_mms_E]))
        b_ui = float(np.mean([r["suprathermal_band_sensitivity"][bname]["U_nt_ion_nPa"] for r in brk_thm]))
        b_ue = float(np.mean([r["suprathermal_band_sensitivity"][bname]["U_nt_elec_nPa"] for r in brk_thm]))
        b_fq = float(np.mean([r["suprathermal_band_sensitivity"][bname]["frac_Q_nt"] for r in brk_thm]))
        t_ui = thc_ev["suprathermal_band_sensitivity"][bname]["U_nt_ion_nPa"]
        t_ue = thc_ev["suprathermal_band_sensitivity"][bname]["U_nt_elec_nPa"]
        t_fq = thc_ev["suprathermal_band_sensitivity"][bname]["frac_Q_nt"]
        matched_sens_rows.append({
            "band": bname, "description": desc,
            "MMS_MidTail_Ui_nPa": round(m_ui, 5), "MMS_MidTail_Ue_nPa": round(m_ue, 5), "MMS_MidTail_fQ": round(m_fq, 5),
            "MMS_Non100T_Ui_nPa": round(me_ui, 5), "MMS_Non100T_Ue_nPa": round(me_ue, 5), "MMS_Non100T_fQ": round(me_fq, 5),
            "THEMIS_THC_Ui_nPa": round(t_ui, 5), "THEMIS_THC_Ue_nPa": round(t_ue, 5), "THEMIS_THC_fQ": round(t_fq, 5),
            "THEMIS_Braking_Ui_nPa": round(b_ui, 5), "THEMIS_Braking_Ue_nPa": round(b_ue, 5), "THEMIS_Braking_fQ": round(b_fq, 5),
            "ratio_Brk_vs_MMSMid_Ui": round(b_ui / max(m_ui, 1e-12), 2),
            "ratio_Brk_vs_MMSMid_Ue": round(b_ue / max(m_ue, 1e-12), 2),
            "ratio_Brk_vs_MMSMid_fQ": round(b_fq / max(m_fq, 1e-12), 2),
            "ratio_Brk_vs_THC_Ui": round(b_ui / max(t_ui, 1e-12), 2),
        })

    # All-clean-eye MMS FEEPS cross-check summary on primary [77,300]i / [60,300]e plaw band
    mms_2i = float(np.mean([r["energy_density_nPa"]["U_nt_ion_matched_77_300"] for r in mid_mms]))
    mms_ai = float(np.mean([r["mms_all_clean_eyes_nPa"]["U_nt_ion_77_300_plaw"] for r in mid_mms]))
    mms_2e = float(np.mean([r["energy_density_nPa"]["U_nt_elec_matched_60_300"] for r in mid_mms]))
    mms_ae = float(np.mean([r["mms_all_clean_eyes_nPa"]["U_nt_elec_60_300_plaw"] for r in mid_mms]))
    mms_eye_check = {
        "band": "plaw_i77_e60",
        "MMS_MidTail_2eye_Ui_nPa": round(mms_2i, 6),
        "MMS_MidTail_all_clean_eyes_Ui_nPa": round(mms_ai, 6),
        "ion_shift_pct": round(100.0 * (mms_ai / max(mms_2i, 1e-12) - 1.0), 1),
        "MMS_MidTail_2eye_Ue_nPa": round(mms_2e, 6),
        "MMS_MidTail_all_clean_eyes_Ue_nPa": round(mms_ae, 6),
        "elec_shift_pct": round(100.0 * (mms_ae / max(mms_2e, 1e-12) - 1.0), 1),
    }

    # Same-mission THEMIS full conjunction table & radial DF arrival timing
    themis_all_9 = sorted([r for r in all_ev if r["mission"] == "THEMIS"] + ext_ev, key=lambda r: (r["conjunction"], r["X_GSM_RE"]))
    conj_df_timing = {}
    for cj in ("2009-02-27", "2009-03-17", "2009-02-15"):
        sub_c = [r for r in themis_all_9 if r["conjunction"] == cj]
        ref_r = sub_c[0]
        rows_t = []
        for r in sub_c:
            dt_s = r["t_DF_unix"] - ref_r["t_DF_unix"]
            dx_re = r["X_GSM_RE"] - ref_r["X_GSM_RE"]
            v_df = round((dx_re * R_E_KM) / dt_s, 1) if abs(dt_s) > 1.0 else None
            rows_t.append({"event": r["event"], "X_GSM_RE": r["X_GSM_RE"], "t_DF_utc": r["t_DF_utc"],
                           "dt_from_outermost_s": round(dt_s, 1), "v_DF_apparent_km_s": v_df})
        conj_df_timing[cj] = rows_t

    # Exact finite-sample 1-sided combinatorial permutation p-values (Braking N=6 vs MMS Mid-Tail N=5 full / N=3 vx>0)
    def exact_perm_p(a, b):
        obs = float(np.mean(b) - np.mean(a))
        pool = list(a) + list(b)
        na, nb = len(a), len(b)
        tot = sum(pool)
        ge, ncomb = 0, 0
        for c in itertools.combinations(range(na + nb), na):
            sa = sum(pool[i] for i in c)
            if ((tot - sa) / nb - sa / na) >= obs - 1e-15:
                ge += 1
            ncomb += 1
        return {"ge": ge, "total_perms": ncomb, "p_one_sided": round(ge / ncomb, 4)}

    perm_pvals = {
        "U_nt_ion_77_300_full_5v6": exact_perm_p([r["energy_density_nPa"]["U_nt_ion_matched_77_300"] for r in mid_mms],
                                                 [r["energy_density_nPa"]["U_nt_ion_matched_77_300"] for r in brk_thm]),
        "U_nt_ion_77_300_Eonly_3v6": exact_perm_p([r["earthward_only_budget"]["U_nt_ion_matched_nPa"] for r in mid_mms_E],
                                                  [r["earthward_only_budget"]["U_nt_ion_matched_nPa"] for r in brk_thm]),
        "U_nt_elec_60_300_full_5v6": exact_perm_p([r["energy_density_nPa"]["U_nt_elec_matched_60_300"] for r in mid_mms],
                                                  [r["energy_density_nPa"]["U_nt_elec_matched_60_300"] for r in brk_thm]),
        "frac_Q_nt_matched_full_5v6": exact_perm_p([r["flux_shares"]["frac_Q_nt_matched"] for r in mid_mms],
                                                   [r["flux_shares"]["frac_Q_nt_matched"] for r in brk_thm]),
        "frac_Q_nt_matched_Eonly_3v6": exact_perm_p([r["earthward_only_budget"]["flux_shares"]["frac_Q_nt"] for r in mid_mms_E],
                                                    [r["earthward_only_budget"]["flux_shares"]["frac_Q_nt"] for r in brk_thm]),
    }

    out = {
        "metadata": {
            "matched_energy_bounds_keV": {"ions": [MATCH_ION_LO, MATCH_ION_HI], "electrons": [MATCH_ELEC_LO, MATCH_ELEC_HI], "quadrature": "piecewise_powerlaw_GL8"},
            "mission_confounding_note": "In the 13 original crossings, all 5 mid-tail events (X <= -19.32 R_E) are MMS (4/5 net tailward; MMS_20170706 and MMS_20170801 are 100% tailward) and all 6 flow-braking events (X >= -11.08 R_E) are THEMIS.",
            "same_mission_extension_note": "THB_20090227 (-20.06 R_E, 96.5% Earthward) and THC_20090317 (-15.48 R_E, 76.2% Earthward) are analyzed separately from the exact same THEMIS conjunction windows to provide a mission-consistent Earthward mid-tail-to-braking check without altering the 13-event primary ensemble.",
            "kaw_withdrawal_note": "Observed <|S_w,par|/|S_w|> matches isotropic (0.500) and circular-shift uncorrelated surrogate nulls within -0.015 to +0.021 on all 13 events, 20 s coherent wave-packet fraction is 0.0% on all 7 THEMIS events (0.0-7.0% MMS), plasma-frame coherence is weak (0.013-0.051 MMS, 0.106-0.283 THEMIS), and observed magnetic compressibility exceeds KAW predictions by 1.2x-4.0x on all 7 THEMIS events; field-aligned KAW radiation is therefore NOT claimed.",
        },
        "events": all_ev,
        "group_summaries": group_summary,
        "cutoff_sensitivity": cutoff_summary,
        "matched_energy_sensitivity": matched_sens_rows,
        "exact_permutation_pvals": perm_pvals,
        "mms_all_clean_eyes_crosscheck": mms_eye_check,
        "same_mission_themis_conjunction_extension": {
            "added_probes": ext_ev,
            "conjunction_20090227_5SC_events": [r["event"] for r in themis_all_9 if r["conjunction"] == "2009-02-27"],
            "conjunction_20090317_2SC_events": [r["event"] for r in themis_all_9 if r["conjunction"] == "2009-03-17"],
            "conjunction_20090215_2SC_events": [r["event"] for r in themis_all_9 if r["conjunction"] == "2009-02-15"],
            "conjunction_df_timing": conj_df_timing,
        },
    }
    out_json = os.path.join(SCRIPT_DIR, "mms_themis_budget.json")
    with open(out_json, "w") as f:
        json.dump(out, f, indent=2)

    # Export radial_energy_budget.csv (exact 13 original crossings)
    with open(os.path.join(SCRIPT_DIR, "radial_energy_budget.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow([
            "event", "mission", "X_GSM_RE", "Bz_mean_nT", "Bz_over_Btot", "n0_cm3", "Ti_eV", "Te_eV", "beta_i",
            "flow_class", "vx_med_km_s", "vx_mean_km_s", "frac_earthward", "vx_abs_p95_km_s",
            "K_i_x_mWm2", "H_i_x_mWm2", "H_e_x_mWm2", "Q_nt_x_matched_mWm2", "S_tot_x_mWm2",
            "K_i_mWm2", "H_i_mWm2", "H_e_mWm2", "Q_nt_matched_mWm2", "S_tot_mWm2",
            "frac_Ki", "frac_Hi", "frac_He", "frac_Qnt_matched", "frac_Stot",
            "frac_Ki_earthward_only", "U_nt_elec_60_300_plaw_nPa", "U_nt_ion_77_300_plaw_nPa",
            "S_wave_0p05_mWm2", "S_wave_pf_0p05_mWm2", "S_wave_par_net_0p05_mWm2",
            "mean_abs_cos_obs", "mean_abs_cos_surr", "pkt_frac_20s", "coh_pf_0p05", "CB_obs", "CB_KAW_pred",
        ])
        for r in all_ev:
            fd, ef, fs, ed = r["flow_direction"], r["energy_flux_mWm2"], r["flux_shares"], r["energy_density_nPa"]
            c05 = [c for c in r["poynting"]["method_B_cutoffs"] if abs(c["f_c_Hz"] - 0.05) < 1e-6][0]
            fki_e = r["earthward_only_budget"]["flux_shares"]["frac_K_i"] if r["earthward_only_budget"] else ""
            w.writerow([
                r["event"], r["mission"], r["X_GSM_RE"], r["Bz_mean_nT"], r["Bz_over_Btot"],
                r["n0_cm3"], r["Ti_eV"], r["Te_eV"], r["beta_i"],
                fd["class"], fd["vx_median_km_s"], fd["vx_mean_km_s"], fd["frac_samples_earthward"], fd["vx_abs_p95_km_s"],
                ef["K_i_x"], ef["H_i_x"], ef["H_e_x"], ef["Q_nt_x_matched"], ef["S_tot_x"],
                ef["K_i"], ef["H_i"], ef["H_e"], ef["Q_nt_matched"], ef["S_tot"],
                fs["frac_K_i"], fs["frac_H_i"], fs["frac_H_e"], fs["frac_Q_nt_matched"], fs["frac_S_tot"],
                fki_e, ed["U_nt_elec_matched_60_300"], ed["U_nt_ion_matched_77_300"],
                ef["S_wave_0p05"], ef["S_wave_pf_0p05"], ef["S_wave_par_net_0p05"],
                c05["mean_abs_cos_obs"], c05["mean_abs_cos_surrogate"], c05["coherent_packet_frac_20s"],
                c05["coherence_dEperp_dBperp_pf"], c05["magnetic_compressibility_obs"], c05["magnetic_compressibility_KAW_pred"],
            ])

    # Export poynting_cutoff_sensitivity.csv
    with open(os.path.join(SCRIPT_DIR, "poynting_cutoff_sensitivity.csv"), "w", newline="") as f:
        w = csv.writer(f)
        cols = list(cutoff_summary[0].keys())
        w.writerow(cols)
        for c in cutoff_summary:
            w.writerow([c[k] for k in cols])

    # Export matched_energy_sensitivity.csv
    with open(os.path.join(SCRIPT_DIR, "matched_energy_sensitivity.csv"), "w", newline="") as f:
        w = csv.writer(f)
        cols = list(matched_sens_rows[0].keys())
        w.writerow(cols)
        for row in matched_sens_rows:
            w.writerow([row[k] for k in cols])

    # Export themis_same_mission_conjunctions.csv (all 9 THEMIS crossings across 3 conjunction dates)
    with open(os.path.join(SCRIPT_DIR, "themis_same_mission_conjunctions.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow([
            "conjunction", "role", "event", "X_GSM_RE", "frac_earthward", "vx_med_km_s", "vx_p95_km_s",
            "K_i_x_mWm2", "H_i_x_mWm2", "H_e_x_mWm2", "Q_nt_x_mWm2", "S_tot_x_mWm2",
            "frac_Ki", "frac_Ki_E_only", "frac_Hi", "frac_He", "frac_Qnt_matched", "frac_Stot",
            "U_nt_ion_77_300_plaw_nPa", "U_nt_elec_60_300_plaw_nPa", "U_nt_elec_30_300_themis_only_nPa",
        ])
        ext_names = {e["name"] for e in THEMIS_CONJ_EXTENSION}
        for r in themis_all_9:
            fd, ef, fs, ed = r["flow_direction"], r["energy_flux_mWm2"], r["flux_shares"], r["energy_density_nPa"]
            fki_e = r["earthward_only_budget"]["flux_shares"]["frac_K_i"] if r["earthward_only_budget"] else ""
            w.writerow([
                r["conjunction"], "extension" if r["event"] in ext_names else "original", r["event"], r["X_GSM_RE"],
                fd["frac_samples_earthward"], fd["vx_median_km_s"], fd["vx_p95_km_s"],
                ef["K_i_x"], ef["H_i_x"], ef["H_e_x"], ef["Q_nt_x_matched"], ef["S_tot_x"],
                fs["frac_K_i"], fki_e, fs["frac_H_i"], fs["frac_H_e"], fs["frac_Q_nt_matched"], fs["frac_S_tot"],
                ed["U_nt_ion_matched_77_300"], ed["U_nt_elec_matched_60_300"], ed["U_nt_elec_30_300_themis_only"],
            ])

    print(f"\nSaved upgraded Pillar 1 & 2 survey -> {out_json}", flush=True)


if __name__ == "__main__":
    main()
