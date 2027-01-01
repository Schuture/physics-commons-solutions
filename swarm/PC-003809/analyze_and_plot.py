"""
PC-003809: Post-processing, Verner+1996 host absorption, unified HMXB-only (M_donor >= 5 Msun)
and Total-XRB (all donors >= 2 Msun) + SNR-thermal + IC-CMB channel comparison, dominance phase
diagrams, convergence summary, and figures.

Reads JSONs from .tmp/PC-003809/runs/ (or $PC003809_RUNS) and writes compact outputs to
results/ and figures/ alongside this script.
Optional --baseline-dir <dir> merges untouched baseline summary rows (e.g. convergence/MIST/
minor BPS variants) when running a targeted subset of SEVN runs.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
if "PC003809_RUNS" in os.environ:
    DEFAULT_RUNS_DIR = os.environ["PC003809_RUNS"]
elif os.path.isdir(os.path.join(HERE, "..", ".tmp", "PC-003809", "runs")):
    DEFAULT_RUNS_DIR = os.path.abspath(os.path.join(HERE, "..", ".tmp", "PC-003809", "runs"))
else:
    DEFAULT_RUNS_DIR = os.path.abspath(os.path.join(HERE, "..", "..", ".tmp", "PC-003809", "runs"))

RES_DIR = os.path.join(HERE, "results")
FIG_DIR = os.path.join(HERE, "figures")
sys.path.insert(0, HERE)
import snr_ic_model as sim

# Anchored literature values directly opened from arXiv HTML sources:
# Lehmer et al. (2024, arXiv:2410.19901, ApJS) Table 7: 0.5-8 keV, 0-100 Myr, Z_sun units
LEHMER24_TABLE7 = [
    (0.020, 41.85, 1.15, 1.71),
    (0.034, 41.60, 0.91, 1.45),
    (0.056, 41.31, 0.69, 1.18),
    (0.095, 41.02, 0.63, 0.92),
    (0.159, 40.70, 0.57, 0.68),
    (0.267, 40.36, 0.47, 0.46),
    (0.448, 40.00, 0.38, 0.40),
    (0.753, 39.65, 0.31, 0.35),
    (1.064, 39.43, 0.35, 0.39),
    (1.503, 39.24, 0.42, 0.43),
]
# Gessey-Jones et al. (2025, arXiv:2502.18098, Nat. Astron.) Table 1: 0.20-95.65 keV
# f_X,III normalized so 1 = 3e40 erg s^-1 (Msun yr^-1)^-1
GJ25_TABLE1 = {
    "sal": 0.29 * 3e40,
    "int2": 2.85 * 3e40,
    "int1": 35.27 * 3e40,
    "int05": 46.40 * 3e40,
    "int0": 75.24 * 3e40,
    "top": 3.21 * 3e40,
}

CHAN_NAMES = ["BH_HMXB_RLO", "BH_HMXB_WIND", "NS_HMXB_RLO", "NS_HMXB_WIND", "BH_LMXB", "NS_LMXB"]
HMXB_CHANS = ["BH_HMXB_RLO", "BH_HMXB_WIND", "NS_HMXB_RLO", "NS_HMXB_WIND"]
LMXB_CHANS = ["BH_LMXB", "NS_LMXB"]
SN_CATS = ["ECSN", "NS_CCSN", "BH_fb", "BH_DC", "PPISN", "PISN", "WD_other"]
EDD_NAMES = ["cap", "slim", "uncap"]


def jackknife_err(val_buckets: np.ndarray, mass_buckets: np.ndarray) -> tuple[float, float]:
    """Delete-one jackknife mean and 1-sigma SE for ratio sum(val)/sum(mass)."""
    tot_v = float(np.sum(val_buckets))
    tot_m = float(np.sum(mass_buckets))
    if tot_m <= 0.0:
        return 0.0, 0.0
    full = tot_v / tot_m
    n = len(val_buckets)
    if n < 2:
        return full, 0.0
    ests = []
    for i in range(n):
        mi = tot_m - mass_buckets[i]
        vi = tot_v - val_buckets[i]
        if mi > 0.0:
            ests.append(vi / mi)
    ests_a = np.array(ests)
    se = math.sqrt((len(ests_a) - 1) / len(ests_a) * float(np.sum((ests_a - np.mean(ests_a)) ** 2)))
    return full, se


def band_int(E_edges: np.ndarray, dLdE: np.ndarray, elo: float, ehi: float) -> float:
    Ec = np.sqrt(E_edges[:-1] * E_edges[1:])
    dE = np.diff(E_edges)
    m = (Ec >= elo) & (Ec <= ehi)
    return float(np.sum(dLdE[..., m] * dE[m]))


def band_int_vec(E_edges: np.ndarray, dLdE_2d: np.ndarray, elo: float, ehi: float) -> np.ndarray:
    """Band integral along the last axis for a 2D array [N, NE]."""
    Ec = np.sqrt(E_edges[:-1] * E_edges[1:])
    dE = np.diff(E_edges)
    m = (Ec >= elo) & (Ec <= ehi)
    return np.sum(dLdE_2d[:, m] * dE[None, m], axis=1)


def summarize_run(d: dict, vt: dict, f_sc: float = 0.15, gamma_c: float = 1.8) -> dict:
    """
    Summarize a single SEVN driver JSON into BOTH:
      - HMXB-only (instantaneous donor mass M_donor >= 5 Msun; channels 0-3)
      - Total XRB (all accreting donors >= mtrack_min = 2 Msun; channels 0-5)
    All primary band luminosities and jackknife SEs use the exact photon-conserving
    bin-averaged SIMPL kernel (apply_simpl_comptonization) so that HMXB + LMXB == Total XRB
    and SFH(1000 Myr) == L_05_2 identically. C++ midpoint jackknife values are also retained
    (*_cpp) for exact regression verification against earlier outputs.
    """
    cfg = d["config"]
    st = d["stats"]
    M = float(st["M_total_formed"])
    Ee = np.array(d["E_edges_keV"])
    Ec = np.sqrt(Ee[:-1] * Ee[1:])
    Te = np.array(d["T_edges_Myr"])

    dLdE_edd_t = np.array(d["dLdE_edd_flat"]).reshape(3, 24, 60) / M
    dLdE_chan_t = np.array(d["dLdE_chan_flat"]).reshape(6, 24, 60) / M
    has_hmxb_full = "dLdE_hmxb_edd_flat" in d
    if has_hmxb_full:
        dLdE_hmxb_edd_t = np.array(d["dLdE_hmxb_edd_flat"]).reshape(3, 24, 60) / M
    else:
        dLdE_hmxb_edd_t = np.zeros_like(dLdE_edd_t)
        dLdE_hmxb_edd_t[1] = dLdE_chan_t[:4].sum(axis=0)

    dLdE_edd = dLdE_edd_t.sum(axis=1)           # [3, 60] Total XRB
    dLdE_hmxb_edd = dLdE_hmxb_edd_t.sum(axis=1) # [3, 60] HMXB only
    dLdE_chan = dLdE_chan_t.sum(axis=1)         # [6, 60]

    # Exact photon-conserving bin-averaged SIMPL Comptonization
    dLdE_edd_sc = sim.apply_simpl_comptonization(Ee, dLdE_edd, f_sc=f_sc, gamma_c=gamma_c)
    dLdE_hmxb_edd_sc = sim.apply_simpl_comptonization(Ee, dLdE_hmxb_edd, f_sc=f_sc, gamma_c=gamma_c)
    dLdE_slim_t_sc = sim.apply_simpl_comptonization(Ee, dLdE_edd_t[1], f_sc=f_sc, gamma_c=gamma_c)
    dLdE_hmxb_slim_t_sc = sim.apply_simpl_comptonization(Ee, dLdE_hmxb_edd_t[1], f_sc=f_sc, gamma_c=gamma_c)

    # Jackknife errors (exact bin-averaged SIMPL on saved per-bucket MCD spectra if present,
    # plus C++ midpoint regression values)
    jm = np.array(d["jack_mass"])
    l052_tot_cpp, e052_tot_cpp = jackknife_err(np.array(d["jack_05_2_sc"]), jm)
    l052_tot_no, e052_tot_no = jackknife_err(np.array(d["jack_05_2_no"]), jm)
    lbol_tot, ebol_tot = jackknife_err(np.array(d["jack_bol"]), jm)

    if "dLdE_jack_mcd_flat" in d:
        j_tot_mcd = np.array(d["dLdE_jack_mcd_flat"]).reshape(len(jm), 60)
        j_tot_sc = sim.apply_simpl_comptonization(Ee, j_tot_mcd, f_sc=f_sc, gamma_c=gamma_c)
        l052_tot_sc, e052_tot_sc = jackknife_err(band_int_vec(Ee, j_tot_sc, 0.5, 2.0), jm)
        l058_tot_sc, e058_tot_sc = jackknife_err(band_int_vec(Ee, j_tot_sc, 0.5, 8.0), jm)
        l012_tot_sc, e012_tot_sc = jackknife_err(band_int_vec(Ee, j_tot_sc, 0.1, 2.0), jm)
        l210_tot_sc, e210_tot_sc = jackknife_err(band_int_vec(Ee, j_tot_sc, 2.0, 10.0), jm)
        l0295_tot_sc, e0295_tot_sc = jackknife_err(band_int_vec(Ee, j_tot_sc, 0.2, 95.65), jm)
    else:
        l052_tot_sc, e052_tot_sc = band_int(Ee, dLdE_edd_sc[1], 0.5, 2.0), e052_tot_cpp
        l058_tot_sc, e058_tot_sc = jackknife_err(np.array(d["jack_05_8_sc"]), jm)
        l012_tot_sc, e012_tot_sc = jackknife_err(np.array(d["jack_01_2_sc"]), jm)
        l210_tot_sc, e210_tot_sc = jackknife_err(np.array(d["jack_2_10_sc"]), jm)
        l0295_tot_sc, e0295_tot_sc = band_int(Ee, dLdE_edd_sc[1], 0.2, 95.65), 0.0

    if "dLdE_hmxb_jack_mcd_flat" in d:
        j_h_mcd = np.array(d["dLdE_hmxb_jack_mcd_flat"]).reshape(len(jm), 60)
        j_h_sc = sim.apply_simpl_comptonization(Ee, j_h_mcd, f_sc=f_sc, gamma_c=gamma_c)
        l052_h_sc, e052_h_sc = jackknife_err(band_int_vec(Ee, j_h_sc, 0.5, 2.0), jm)
        l058_h_sc, e058_h_sc = jackknife_err(band_int_vec(Ee, j_h_sc, 0.5, 8.0), jm)
        l012_h_sc, e012_h_sc = jackknife_err(band_int_vec(Ee, j_h_sc, 0.1, 2.0), jm)
        l210_h_sc, e210_h_sc = jackknife_err(band_int_vec(Ee, j_h_sc, 2.0, 10.0), jm)
        l0295_h_sc, e0295_h_sc = jackknife_err(band_int_vec(Ee, j_h_sc, 0.2, 95.65), jm)
        l052_h_cpp, _ = jackknife_err(np.array(d["jack_hmxb_05_2_sc"]), jm)
        l052_h_no, e052_h_no = jackknife_err(np.array(d["jack_hmxb_05_2_no"]), jm)
        lbol_h, ebol_h = jackknife_err(np.array(d["jack_hmxb_bol"]), jm)
    else:
        l052_h_sc, e052_h_sc = band_int(Ee, dLdE_hmxb_edd_sc[1], 0.5, 2.0), 0.0
        l058_h_sc, e058_h_sc = band_int(Ee, dLdE_hmxb_edd_sc[1], 0.5, 8.0), 0.0
        l012_h_sc, e012_h_sc = band_int(Ee, dLdE_hmxb_edd_sc[1], 0.1, 2.0), 0.0
        l210_h_sc, e210_h_sc = band_int(Ee, dLdE_hmxb_edd_sc[1], 2.0, 10.0), 0.0
        l0295_h_sc, e0295_h_sc = band_int(Ee, dLdE_hmxb_edd_sc[1], 0.2, 95.65), 0.0
        l052_h_cpp = l052_h_sc
        l052_h_no, e052_h_no = band_int(Ee, dLdE_hmxb_edd[1], 0.5, 2.0), 0.0
        lbol_h, ebol_h = 0.0, 0.0

    # SFH constant-SFR windows (0 -> exact T_sfh via fractional bin overlap)
    sfh_tot_05_2, sfh_tot_05_8, sfh_tot_05_8_mcd = {}, {}, {}
    sfh_hmxb_05_2, sfh_hmxb_05_8, sfh_hmxb_05_8_mcd = {}, {}, {}
    for t_win in [10.0, 30.0, 100.0, 300.0, 1000.0]:
        frac = np.clip((t_win - Te[:-1]) / (Te[1:] - Te[:-1]), 0.0, 1.0)
        if np.any(frac > 0.0):
            sp_tot = (dLdE_slim_t_sc * frac[:, None]).sum(axis=0)
            sp_tot_mcd = (dLdE_edd_t[1] * frac[:, None]).sum(axis=0)
            sfh_tot_05_2[str(int(t_win))] = band_int(Ee, sp_tot, 0.5, 2.0)
            sfh_tot_05_8[str(int(t_win))] = band_int(Ee, sp_tot, 0.5, 8.0)
            sfh_tot_05_8_mcd[str(int(t_win))] = band_int(Ee, sp_tot_mcd, 0.5, 8.0)

            sp_h = (dLdE_hmxb_slim_t_sc * frac[:, None]).sum(axis=0)
            sp_h_mcd = (dLdE_hmxb_edd_t[1] * frac[:, None]).sum(axis=0)
            sfh_hmxb_05_2[str(int(t_win))] = band_int(Ee, sp_h, 0.5, 2.0)
            sfh_hmxb_05_8[str(int(t_win))] = band_int(Ee, sp_h, 0.5, 8.0)
            sfh_hmxb_05_8_mcd[str(int(t_win))] = band_int(Ee, sp_h_mcd, 0.5, 8.0)

    # SSP L_X(t)/M_star [erg/s/Msun]
    dt_Myr = np.diff(Te)
    ssp_tot_05_2 = [band_int(Ee, dLdE_slim_t_sc[it], 0.5, 2.0) / (dt_Myr[it] * 1e6) for it in range(len(dt_Myr))]
    ssp_tot_05_8 = [band_int(Ee, dLdE_slim_t_sc[it], 0.5, 8.0) / (dt_Myr[it] * 1e6) for it in range(len(dt_Myr))]
    ssp_hmxb_05_2 = [band_int(Ee, dLdE_hmxb_slim_t_sc[it], 0.5, 2.0) / (dt_Myr[it] * 1e6) for it in range(len(dt_Myr))]
    ssp_hmxb_05_8 = [band_int(Ee, dLdE_hmxb_slim_t_sc[it], 0.5, 8.0) / (dt_Myr[it] * 1e6) for it in range(len(dt_Myr))]

    # SN summary (bin + sin per Msun formed)
    sn_cnt = np.array(d["sn_count_flat"]).reshape(2, 7, 24) / M
    sn_mej = np.array(d["sn_mej_flat"]).reshape(2, 7, 24) / M
    sn_ep = np.array(d["sn_ep_pisn_flat"]).reshape(2, 7, 24) / M
    sn_tot = sn_cnt.sum(axis=(0, 2))
    sn_mej_tot = sn_mej.sum(axis=(0, 2))
    sn_ep_tot = float(sn_ep[:, 5, :].sum())
    sn_by_cat = {SN_CATS[i]: float(sn_tot[i]) for i in range(7)}
    sn_mej_mean = {SN_CATS[i]: (float(sn_mej_tot[i] / sn_tot[i]) if sn_tot[i] > 0 else 0.0) for i in range(7)}

    # Channel 0.5-2 keV breakdown (with exact bin-averaged SIMPL)
    chan_05_2 = {}
    for ic, cn in enumerate(CHAN_NAMES):
        sp = sim.apply_simpl_comptonization(Ee, dLdE_chan[ic], f_sc=f_sc, gamma_c=gamma_c)
        chan_05_2[cn] = band_int(Ee, sp, 0.5, 2.0)

    # Comptonization sensitivity for slim (HMXB-only and Total XRB)
    sc_sens_hmxb, sc_sens_tot = {}, {}
    for (fs, gc) in [(0.0, 1.8), (0.15, 1.8), (0.30, 1.7), (0.30, 2.2), (0.50, 1.8)]:
        sph = sim.apply_simpl_comptonization(Ee, dLdE_hmxb_edd[1], f_sc=fs, gamma_c=gc)
        sc_sens_hmxb[f"f{fs}_g{gc}"] = {
            "L_05_2": band_int(Ee, sph, 0.5, 2.0),
            "L_05_8": band_int(Ee, sph, 0.5, 8.0),
            "L_02_95": band_int(Ee, sph, 0.2, 95.65),
        }
        spt = sim.apply_simpl_comptonization(Ee, dLdE_edd[1], f_sc=fs, gamma_c=gc)
        sc_sens_tot[f"f{fs}_g{gc}"] = {
            "L_05_2": band_int(Ee, spt, 0.5, 2.0),
            "L_05_8": band_int(Ee, spt, 0.5, 8.0),
            "L_02_95": band_int(Ee, spt, 0.2, 95.65),
        }

    # Eddington mode band tables (with fiducial exact bin-averaged SIMPL)
    tot_edd_bands, hmxb_edd_bands = {}, {}
    for em, en in enumerate(EDD_NAMES):
        tot_edd_bands[en] = {
            "L_05_2": band_int(Ee, dLdE_edd_sc[em], 0.5, 2.0),
            "L_01_2": band_int(Ee, dLdE_edd_sc[em], 0.1, 2.0),
            "L_05_8": band_int(Ee, dLdE_edd_sc[em], 0.5, 8.0),
            "L_2_10": band_int(Ee, dLdE_edd_sc[em], 2.0, 10.0),
            "L_02_95": band_int(Ee, dLdE_edd_sc[em], 0.2, 95.65),
            "L_05_2_mcd": band_int(Ee, dLdE_edd[em], 0.5, 2.0),
        }
        hmxb_edd_bands[en] = {
            "L_05_2": band_int(Ee, dLdE_hmxb_edd_sc[em], 0.5, 2.0),
            "L_01_2": band_int(Ee, dLdE_hmxb_edd_sc[em], 0.1, 2.0),
            "L_05_8": band_int(Ee, dLdE_hmxb_edd_sc[em], 0.5, 8.0),
            "L_2_10": band_int(Ee, dLdE_hmxb_edd_sc[em], 2.0, 10.0),
            "L_02_95": band_int(Ee, dLdE_hmxb_edd_sc[em], 0.2, 95.65),
            "L_05_2_mcd": band_int(Ee, dLdE_hmxb_edd[em], 0.5, 2.0),
        }

    return {
        "config": cfg,
        "stats": st,
        "has_hmxb_full": has_hmxb_full,
        "M_total_formed": M,
        "n_xrb": int(st.get("n_xrb_binaries", 0)),
        "n_hmxb": int(st.get("n_hmxb_binaries", -1)),
        # HMXB-only (M_donor >= 5 Msun)
        "L_hmxb_05_2_sc": l052_h_sc, "err_hmxb_05_2_sc": e052_h_sc,
        "L_hmxb_05_2_sc_cpp": l052_h_cpp,
        "L_hmxb_05_2_mcd": l052_h_no, "err_hmxb_05_2_mcd": e052_h_no,
        "L_hmxb_05_8_sc": l058_h_sc, "err_hmxb_05_8_sc": e058_h_sc,
        "L_hmxb_01_2_sc": l012_h_sc, "err_hmxb_01_2_sc": e012_h_sc,
        "L_hmxb_2_10_sc": l210_h_sc, "err_hmxb_2_10_sc": e210_h_sc,
        "L_hmxb_02_95_sc": l0295_h_sc, "err_hmxb_02_95_sc": e0295_h_sc,
        "L_hmxb_bol": lbol_h, "err_hmxb_bol": ebol_h,
        "hmxb_edd_bands": hmxb_edd_bands,
        "hmxb_sfh_05_2": sfh_hmxb_05_2,
        "hmxb_sfh_05_8": sfh_hmxb_05_8,
        "hmxb_sfh_05_8_mcd": sfh_hmxb_05_8_mcd,
        "hmxb_ssp_05_2": ssp_hmxb_05_2,
        "hmxb_ssp_05_8": ssp_hmxb_05_8,
        "hmxb_sc_sens": sc_sens_hmxb,
        "dLdE_hmxb_slim_sc": dLdE_hmxb_edd_sc[1].tolist(),
        "dLdE_hmxb_cap_sc": dLdE_hmxb_edd_sc[0].tolist(),
        "dLdE_hmxb_uncap_sc": dLdE_hmxb_edd_sc[2].tolist(),
        # Total XRB (all donors >= 2 Msun)
        "L_tot_05_2_sc": l052_tot_sc, "err_tot_05_2_sc": e052_tot_sc,
        "L_tot_05_2_sc_cpp": l052_tot_cpp, "err_tot_05_2_sc_cpp": e052_tot_cpp,
        "L_tot_05_2_mcd": l052_tot_no, "err_tot_05_2_mcd": e052_tot_no,
        "L_tot_05_8_sc": l058_tot_sc, "err_tot_05_8_sc": e058_tot_sc,
        "L_tot_01_2_sc": l012_tot_sc, "err_tot_01_2_sc": e012_tot_sc,
        "L_tot_2_10_sc": l210_tot_sc, "err_tot_2_10_sc": e210_tot_sc,
        "L_tot_02_95_sc": l0295_tot_sc, "err_tot_02_95_sc": e0295_tot_sc,
        "L_tot_bol": lbol_tot, "err_tot_bol": ebol_tot,
        "tot_edd_bands": tot_edd_bands,
        "tot_sfh_05_2": sfh_tot_05_2,
        "tot_sfh_05_8": sfh_tot_05_8,
        "tot_sfh_05_8_mcd": sfh_tot_05_8_mcd,
        "tot_ssp_05_2": ssp_tot_05_2,
        "tot_ssp_05_8": ssp_tot_05_8,
        "tot_sc_sens": sc_sens_tot,
        "dLdE_tot_slim_sc": dLdE_edd_sc[1].tolist(),
        "dLdE_tot_cap_sc": dLdE_edd_sc[0].tolist(),
        "dLdE_tot_uncap_sc": dLdE_edd_sc[2].tolist(),
        "hmxb_frac_05_2": l052_h_sc / max(l052_tot_sc, 1e-99),
        "chan_05_2": chan_05_2,
        "T_cen_Myr": np.sqrt(Te[:-1] * Te[1:]).tolist(),
        "sn_rate_per_Msun": sn_by_cat,
        "sn_mej_mean_Msun": sn_mej_mean,
        "sn_ep_pisn_erg_per_Msun": sn_ep_tot,
        "sn_pisn_mhe": (np.array(d["sn_pisn_mhe"]) / M).tolist(),
        "E_edges_keV": Ee.tolist(),
        "E_cen_keV": Ec.tolist(),
    }


_SNR_CACHE: dict = {}
_IC_CACHE: dict = {}


def _cached_snr(E_sn, m_e, n_h, z, Ec, Ee, beta_e):
    key = (round(E_sn, -48), round(m_e, 3), n_h, z, beta_e)
    if key not in _SNR_CACHE:
        _SNR_CACHE[key] = sim.compute_snr_thermal_yield(
            E_sn, m_e, n_h, z, Ec, Ee, beta_e=beta_e, n_t=640, n_r_sedov=120
        )["dErad_dE"]
    return _SNR_CACHE[key]


def _cached_ic(E_sn, z, B_G, n_h_ic, eps_e, p_inj, Ec, Ee):
    key = (z, B_G, n_h_ic, eps_e, p_inj)
    if key not in _IC_CACHE:
        _IC_CACHE[key] = sim.compute_ic_cmb_yield(
            1e51, z, B_G, n_h_ic, Ec, Ee, eps_e=eps_e, p_inj=p_inj, n_gamma=480, n_eps_cmb=60
        )["dErad_dE"]
    return _IC_CACHE[key] * (E_sn / 1e51)


def compute_popiii_snr_ic_for_imf(
    s: dict, z: float, n_H: float, B_G: float,
    eps_e: float = 2e-3, p_inj: float = 2.2,
    beta_e: float = 1.0, f_hn: float = 0.0,
    include_dc: bool = False,
) -> dict:
    """
    Compute exact Pop III SNR-thermal and IC-CMB spectra [erg/s/keV / (Msun/yr)] using
    the SAME SEVN remnant/SN counts & ejecta masses as the HMXB population.
    """
    Ee = np.array(s["E_edges_keV"])
    Ec = np.array(s["E_cen_keV"])
    rates = s["sn_rate_per_Msun"]
    mej = s["sn_mej_mean_Msun"]

    dL_snr = np.zeros_like(Ec)
    dL_ic = np.zeros_like(Ec)
    E_mech_per_Msun = 0.0

    components = [
        ("ECSN", 1e51, max(0.5, mej["ECSN"])),
        ("NS_CCSN", (1.0 - f_hn) * 1e51 + f_hn * 1e52, max(2.0, mej["NS_CCSN"])),
        ("BH_fb", (1.0 - f_hn) * 1e51 + f_hn * 1e52, max(5.0, mej["BH_fb"])),
        ("PPISN", 1e51, max(2.0, mej["PPISN"])),
    ]
    if include_dc:
        components.append(("BH_DC", 1e51, max(10.0, mej["BH_DC"])))

    n_h_ic = max(1e-4, n_H * 0.01)
    for cat, E_sn, m_e in components:
        r = rates.get(cat, 0.0)
        if r <= 0.0 or E_sn <= 0.0:
            continue
        E_mech_per_Msun += r * E_sn
        dL_snr += (r / sim.YR_SEC) * _cached_snr(E_sn, m_e, n_H, z, Ec, Ee, beta_e)
        dL_ic += (r / sim.YR_SEC) * _cached_ic(E_sn, z, B_G, n_h_ic, eps_e, p_inj, Ec, Ee)

    pisn_hist = np.array(s["sn_pisn_mhe"])
    if np.sum(pisn_hist) > 0.0:
        mhe_edges = np.geomspace(1.0, 400.0, len(pisn_hist) + 1)
        mhe_cen = np.sqrt(mhe_edges[:-1] * mhe_edges[1:])
        for ib, r_bin in enumerate(pisn_hist):
            if r_bin <= 0.0:
                continue
            mh = float(mhe_cen[ib])
            e_p = max(3.0, 5.0 + 1.304 * (mh - 64.0)) * 1e51
            E_mech_per_Msun += r_bin * e_p
            dL_snr += (r_bin / sim.YR_SEC) * _cached_snr(e_p, mh, n_H, z, Ec, Ee, beta_e)
            dL_ic += (r_bin / sim.YR_SEC) * _cached_ic(e_p, z, B_G, n_h_ic, eps_e, p_inj, Ec, Ee)

    return {
        "dLdE_snr": dL_snr,
        "dLdE_ic": dL_ic,
        "E_mech_per_Msun_erg": E_mech_per_Msun,
        "L_mech_per_SFR": E_mech_per_Msun / sim.YR_SEC,
        "L_snr_05_2": band_int(Ee, dL_snr, 0.5, 2.0),
        "L_snr_01_2": band_int(Ee, dL_snr, 0.1, 2.0),
        "L_ic_05_2": band_int(Ee, dL_ic, 0.5, 2.0),
        "L_ic_01_2": band_int(Ee, dL_ic, 0.1, 2.0),
    }


def _load_baseline_csv(baseline_dir: str | None) -> tuple[dict[str, dict], dict | None]:
    if not baseline_dir:
        return {}, None
    csv_rows: dict[str, dict] = {}
    cp = os.path.join(baseline_dir, "sevn_runs_summary.csv")
    if os.path.isfile(cp):
        with open(cp) as f:
            for row in csv.DictReader(f):
                csv_rows[row["run"]] = row
    mp = os.path.join(baseline_dir, "master_results.json")
    master_base = json.load(open(mp)) if os.path.isfile(mp) else None
    return csv_rows, master_base


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs-dir", default=DEFAULT_RUNS_DIR)
    ap.add_argument("--baseline-dir", default=None)
    args = ap.parse_args()

    os.makedirs(RES_DIR, exist_ok=True)
    os.makedirs(FIG_DIR, exist_ok=True)
    vt = sim.load_verner96_table()
    base_csv, base_master = _load_baseline_csv(args.baseline_dir)

    files = sorted([f for f in os.listdir(args.runs_dir) if f.endswith(".json")])
    if not files:
        raise RuntimeError(f"No run JSONs found in {args.runs_dir}")
    summaries: dict[str, dict] = {}
    sn_overrides: dict[str, dict] = {}
    for fn in files:
        name = fn[:-5]
        with open(os.path.join(args.runs_dir, fn)) as f:
            raw = json.load(f)
        if name.startswith("G_sn_"):
            sn_overrides[name] = summarize_run(raw, vt)
        else:
            summaries[name] = summarize_run(raw, vt)

    # Apply G_sn_* only if any legacy runs lacked native PISN counts
    sn_map = {
        "A_sal_Z1em11": "G_sn_popIII_sal",
        "B_popIII_int2": "G_sn_popIII_int2",
        "A_int1_Z1em11": "G_sn_popIII_int1",
        "B_popIII_int05": "G_sn_popIII_int05",
        "B_popIII_int0": "G_sn_popIII_int0",
        "B_popIII_top": "G_sn_popIII_top",
        "B_popIII_logflat5": "G_sn_popIII_logflat5",
        "C_top_pisn_farmer19": "G_sn_top_farmer19",
        "A_int1_Z5em4": "G_sn_emp_int1",
        "B_emp_top": "G_sn_emp_top",
    }
    for rn, sgn in sn_map.items():
        if rn in summaries and sgn in sn_overrides:
            for k in ["sn_rate_per_Msun", "sn_mej_mean_Msun", "sn_ep_pisn_erg_per_Msun", "sn_pisn_mhe"]:
                summaries[rn][k] = sn_overrides[sgn][k]
    print(f"[ANALYZE] Loaded {len(summaries)} fresh SEVN runs (+ {len(base_csv)} baseline CSV rows available)")

    # Index baseline z_curves chan_05_2 by run name if baseline_master exists
    base_z_by_run: dict[str, dict] = {}
    if base_master:
        for pts in base_master.get("z_curves", {}).values():
            for p in pts:
                base_z_by_run[p["name"]] = p

    # Save compact CSV summary table of ALL runs (fresh + untouched baseline rows)
    csv_path = os.path.join(RES_DIR, "sevn_runs_summary.csv")
    all_run_names = sorted(set(summaries.keys()) | set(base_csv.keys()))
    with open(csv_path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow([
            "run", "Z", "imf", "pairing", "f_b", "ce_alpha", "sn_kicks", "sn_mode", "sn_pisn",
            "eddf", "n_bin", "n_xrb", "n_hmxb", "n_fail_bin", "dm_ratio", "M_total_formed",
            # HMXB-only (M_donor >= 5 Msun) columns
            "L05_2_hmxb_slim_sc", "err_hmxb_05_2_sc", "L05_2_hmxb_cap_sc", "L05_2_hmxb_uncap_sc",
            "L05_2_hmxb_slim_mcd", "L01_2_hmxb_slim_sc", "L05_8_hmxb_slim_sc", "err_hmxb_05_8_sc",
            "L2_10_hmxb_slim_sc", "L02_95_hmxb_slim_sc", "hmxb_frac_05_2",
            # Total-XRB (all donors >= 2 Msun) columns
            "L05_2_tot_slim_sc", "err_tot_05_2_sc", "L05_2_tot_slim_sc_cpp",
            "L05_2_tot_cap_sc", "L05_2_tot_uncap_sc", "L05_2_tot_slim_mcd",
            "L01_2_tot_slim_sc", "L05_8_tot_slim_sc", "err_tot_05_8_sc",
            "L2_10_tot_slim_sc", "L02_95_tot_slim_sc", "L_bol_tot_slim",
            "sn_NS_CCSN", "sn_BH_fb", "sn_BH_DC", "sn_PPISN", "sn_PISN", "wall_s", "source",
        ])
        for name in all_run_names:
            if name in summaries:
                s = summaries[name]
                c = s["config"]; st = s["stats"]
                dm_r = st["dm_jit_sum"] / st["dm_act_sum"] if st["dm_act_sum"] > 0 else 0.0
                w.writerow([
                    name, c["Z"], c["imf"], c["pairing"], c["f_b"], c["ce_alpha"], c["sn_kicks"],
                    c["sn_mode"], c["sn_pisn"], c["eddf"], c["n_bin"], s["n_xrb"], s["n_hmxb"],
                    st["n_bin_failed"], f"{dm_r:.6f}", f"{s['M_total_formed']:.3e}",
                    f"{s['L_hmxb_05_2_sc']:.4e}", f"{s['err_hmxb_05_2_sc']:.4e}",
                    f"{s['hmxb_edd_bands']['cap']['L_05_2']:.4e}", f"{s['hmxb_edd_bands']['uncap']['L_05_2']:.4e}",
                    f"{s['L_hmxb_05_2_mcd']:.4e}", f"{s['L_hmxb_01_2_sc']:.4e}",
                    f"{s['L_hmxb_05_8_sc']:.4e}", f"{s['err_hmxb_05_8_sc']:.4e}",
                    f"{s['L_hmxb_2_10_sc']:.4e}", f"{s['hmxb_edd_bands']['slim']['L_02_95']:.4e}",
                    f"{s['hmxb_frac_05_2']:.4f}",
                    f"{s['L_tot_05_2_sc']:.4e}", f"{s['err_tot_05_2_sc']:.4e}",
                    f"{s['L_tot_05_2_sc_cpp']:.4e}",
                    f"{s['tot_edd_bands']['cap']['L_05_2']:.4e}", f"{s['tot_edd_bands']['uncap']['L_05_2']:.4e}",
                    f"{s['L_tot_05_2_mcd']:.4e}", f"{s['L_tot_01_2_sc']:.4e}",
                    f"{s['L_tot_05_8_sc']:.4e}", f"{s['err_tot_05_8_sc']:.4e}",
                    f"{s['L_tot_2_10_sc']:.4e}", f"{s['tot_edd_bands']['slim']['L_02_95']:.4e}",
                    f"{s['L_tot_bol']:.4e}",
                    f"{s['sn_rate_per_Msun']['NS_CCSN']:.3e}",
                    f"{s['sn_rate_per_Msun']['BH_fb']:.3e}",
                    f"{s['sn_rate_per_Msun']['BH_DC']:.3e}",
                    f"{s['sn_rate_per_Msun']['PPISN']:.3e}",
                    f"{s['sn_rate_per_Msun']['PISN']:.3e}",
                    f"{st['wall_s']:.2f}", "rerun_hmxb",
                ])
            else:
                b = base_csv[name]
                # Check if baseline master had exact HMXB chan_05_2 for this Z-curve run
                hmxb_val, hfrac = "", ""
                if name in base_z_by_run:
                    ch = base_z_by_run[name]["chan_05_2"]
                    hv = sum(ch[k] for k in HMXB_CHANS)
                    tv = sum(ch.values())
                    hmxb_val = f"{hv:.4e}"
                    hfrac = f"{hv / max(tv, 1e-99):.4f}"
                w.writerow([
                    name, b["Z"], b["imf"], b["pairing"], b["f_b"], b["ce_alpha"], b["sn_kicks"],
                    b["sn_mode"], b["sn_pisn"], b["eddf"], b["n_bin"], b["n_xrb"], "",
                    b["n_fail_bin"], b["dm_ratio"], b["M_total_formed"],
                    hmxb_val, "", "", "", "", "", "", "", "", "", hfrac,
                    "", "", b["L05_2_slim_sc"],
                    b["L05_2_cap_sc"], b["L05_2_uncap_sc"], b["L05_2_slim_mcd"],
                    b["L01_2_slim_sc"], b["L05_8_slim_sc"], b["err_05_8_sc"],
                    b["L2_10_slim_sc"], b["L02_95_slim_sc"], b["L_bol_slim"],
                    b["sn_NS_CCSN"], b["sn_BH_fb"], b["sn_BH_DC"], b["sn_PPISN"], b["sn_PISN"],
                    b["wall_s"], "baseline",
                ])

    # 1. Metallicity curves (BOTH HMXB-only and Total XRB; explicitly flagging sample counts!)
    z_curves = {}
    curve_prefixes = ["A_int1_Z", "C_qflat_int1_Z", "F_kroupa_qflat_Z", "A_sal_Z", "F_sal_qflat_Z", "A_kroupa_Z"]
    for prefix in curve_prefixes:
        pts = []
        matched = [
            n for n in all_run_names
            if n.startswith(prefix) or (prefix == "A_sal_Z" and n == "F_sal_Z1em4")
        ]
        for name in matched:
            if name in summaries:
                s = summaries[name]
                pts.append({
                    "name": name, "Z": s["config"]["Z"],
                    "Z_over_Zsun_002": s["config"]["Z"] / 0.02,
                    "Z_over_Zsun_00142": s["config"]["Z"] / 0.0142,
                    "n_xrb": s["n_xrb"], "n_hmxb": s["n_hmxb"],
                    "L_hmxb_05_2": s["L_hmxb_05_2_sc"], "err_hmxb_05_2": s["err_hmxb_05_2_sc"],
                    "L_hmxb_05_2_cap": s["hmxb_edd_bands"]["cap"]["L_05_2"],
                    "L_hmxb_05_2_uncap": s["hmxb_edd_bands"]["uncap"]["L_05_2"],
                    "L_hmxb_05_8": s["L_hmxb_05_8_sc"], "err_hmxb_05_8": s["err_hmxb_05_8_sc"],
                    "L_hmxb_05_8_100Myr_mcd": s["hmxb_sfh_05_8_mcd"].get("100"),
                    "L_tot_05_2": s["L_tot_05_2_sc"], "err_tot_05_2": s["err_tot_05_2_sc"],
                    "L_tot_05_2_cpp": s["L_tot_05_2_sc_cpp"],
                    "L_tot_05_8": s["L_tot_05_8_sc"], "err_tot_05_8": s["err_tot_05_8_sc"],
                    "L_tot_05_8_100Myr_mcd": s["tot_sfh_05_8_mcd"].get("100"),
                    "hmxb_frac_05_2": s["hmxb_frac_05_2"],
                    "chan_05_2": s["chan_05_2"],
                })
            elif name in base_z_by_run:
                bp = base_z_by_run[name]
                br = base_csv.get(name, {})
                ch = bp["chan_05_2"]
                hv = sum(ch[k] for k in HMXB_CHANS)
                tv = sum(ch.values())
                pts.append({
                    "name": name, "Z": bp["Z"],
                    "Z_over_Zsun_002": bp["Z_over_Zsun_002"],
                    "Z_over_Zsun_00142": bp["Z_over_Zsun_00142"],
                    "n_xrb": int(br["n_xrb"]) if "n_xrb" in br else None,
                    "n_hmxb": None,
                    "L_hmxb_05_2": hv, "err_hmxb_05_2": None,
                    "L_hmxb_05_2_cap": None, "L_hmxb_05_2_uncap": None,
                    "L_hmxb_05_8": None, "err_hmxb_05_8": None,
                    "L_hmxb_05_8_100Myr_mcd": None,
                    "L_tot_05_2": tv, "err_tot_05_2": bp["err_05_2"],
                    "L_tot_05_2_cpp": bp["L_05_2"],
                    "L_tot_05_8": bp["L_05_8"], "err_tot_05_8": bp["err_05_8"],
                    "L_tot_05_8_100Myr_mcd": None,
                    "hmxb_frac_05_2": hv / max(tv, 1e-99),
                    "chan_05_2": ch,
                })
        pts.sort(key=lambda x: x["Z"])
        if pts:
            z_curves[prefix.rstrip("_")] = pts

    # Curve-level sampling metadata for honest Review Point 2 disclosure
    z_curve_meta = {}
    for k, pts in z_curves.items():
        n_xrbs = [p["n_xrb"] for p in pts if p["n_xrb"] is not None]
        n_hmxbs = [p["n_hmxb"] for p in pts if p["n_hmxb"] is not None]
        pk_h = max(pts, key=lambda p: p["L_hmxb_05_2"])
        pk_t = max(pts, key=lambda p: p["L_tot_05_2"])
        z_curve_meta[k] = {
            "n_Z_points": len(pts),
            "Z_values": [p["Z"] for p in pts],
            "n_xrb_range": [min(n_xrbs), max(n_xrbs)] if n_xrbs else None,
            "n_hmxb_range": [min(n_hmxbs), max(n_hmxbs)] if n_hmxbs else None,
            "peak_Z_hmxb_05_2": pk_h["Z"],
            "peak_L_hmxb_05_2": pk_h["L_hmxb_05_2"],
            "peak_Z_tot_05_2": pk_t["Z"],
            "peak_L_tot_05_2": pk_t["L_tot_05_2"],
            "well_sampled": bool(n_xrbs and min(n_xrbs) >= 100),
            "note": "Under-sampled shot noise (6-16 XRBs/point; cannot test metallicity trend)" if k == "A_kroupa_Z" else (
                "3 metallicities only (1e-11, 5e-4, 2e-2)" if len(pts) == 3 else "Well-sampled multi-metallicity curve"
            ),
        }

    # 2. Pop III IMF comparison vs Gessey-Jones+25 Table 1 (HMXB-only primary + Total XRB labelled!)
    imf_map = [
        ("sal", "A_sal_Z1em11"),
        ("int2", "B_popIII_int2"),
        ("int1", "A_int1_Z1em11"),
        ("int05", "B_popIII_int05"),
        ("int0", "B_popIII_int0"),
        ("top", "B_popIII_top"),
        ("logflat5", "B_popIII_logflat5"),
    ]
    imf_table = []
    for imf_key, run_name in imf_map:
        if run_name not in summaries:
            continue
        s = summaries[run_name]
        emp_name = {
            "int2": "B_emp_int2", "int1": "A_int1_Z5em4", "int05": "B_emp_int05",
            "int0": "B_emp_int0", "top": "B_emp_top", "sal": "A_sal_Z5em4",
        }.get(imf_key)
        emp_s = summaries.get(emp_name) if emp_name else None
        emp_h_05_2 = emp_s["L_hmxb_05_2_sc"] if emp_s else None
        emp_t_05_2 = emp_s["L_tot_05_2_sc"] if emp_s else None
        gj = GJ25_TABLE1.get(imf_key)
        imf_table.append({
            "imf": imf_key, "run": run_name,
            "n_xrb": s["n_xrb"], "n_hmxb": s["n_hmxb"],
            "hmxb_frac_05_2": s["hmxb_frac_05_2"],
            # HMXB-only (M_donor >= 5 Msun)
            "L_hmxb_05_2_slim": s["L_hmxb_05_2_sc"], "err_hmxb_05_2": s["err_hmxb_05_2_sc"],
            "L_hmxb_05_2_cap": s["hmxb_edd_bands"]["cap"]["L_05_2"],
            "L_hmxb_05_2_uncap": s["hmxb_edd_bands"]["uncap"]["L_05_2"],
            "L_hmxb_02_95_slim": s["hmxb_edd_bands"]["slim"]["L_02_95"],
            "L_hmxb_02_95_cap": s["hmxb_edd_bands"]["cap"]["L_02_95"],
            "L_hmxb_02_95_uncap": s["hmxb_edd_bands"]["uncap"]["L_02_95"],
            "ratio_hmxb_to_GJ25_slim": (s["hmxb_edd_bands"]["slim"]["L_02_95"] / gj) if gj else None,
            "L_hmxb_05_2_emp_5em4": emp_h_05_2,
            "ratio_hmxb_Z0_to_0025Zsun": (s["L_hmxb_05_2_sc"] / emp_h_05_2) if emp_h_05_2 else None,
            # Total XRB (all donors >= 2 Msun) clearly labelled
            "L_tot_05_2_slim": s["L_tot_05_2_sc"], "err_tot_05_2": s["err_tot_05_2_sc"],
            "L_tot_05_2_slim_cpp": s["L_tot_05_2_sc_cpp"],
            "L_tot_05_2_cap": s["tot_edd_bands"]["cap"]["L_05_2"],
            "L_tot_05_2_uncap": s["tot_edd_bands"]["uncap"]["L_05_2"],
            "L_tot_02_95_slim": s["tot_edd_bands"]["slim"]["L_02_95"],
            "ratio_tot_to_GJ25_slim": (s["tot_edd_bands"]["slim"]["L_02_95"] / gj) if gj else None,
            "L_tot_05_2_emp_5em4": emp_t_05_2,
            "ratio_tot_Z0_to_0025Zsun": (s["L_tot_05_2_sc"] / emp_t_05_2) if emp_t_05_2 else None,
            "GJ25_02_95": gj,
            "chan_05_2": s["chan_05_2"],
            "sn_rate_per_Msun": s["sn_rate_per_Msun"],
            "sn_ep_pisn_erg_per_Msun": s["sn_ep_pisn_erg_per_Msun"],
        })

    # Compute exact IMF spreads (max/min across the 7 Pop III IMFs)
    imf_spreads = {}
    if imf_table:
        for mode in ["slim", "cap", "uncap"]:
            hvals = [r[f"L_hmxb_05_2_{mode}"] for r in imf_table]
            tvals = [r[f"L_tot_05_2_{mode}"] for r in imf_table]
            imf_spreads[f"hmxb_05_2_{mode}"] = {
                "min": min(hvals), "max": max(hvals), "ratio": max(hvals) / max(min(hvals), 1e-99),
                "min_imf": min(imf_table, key=lambda r: r[f"L_hmxb_05_2_{mode}"])["imf"],
                "max_imf": max(imf_table, key=lambda r: r[f"L_hmxb_05_2_{mode}"])["imf"],
            }
            imf_spreads[f"tot_xrb_05_2_{mode}"] = {
                "min": min(tvals), "max": max(tvals), "ratio": max(tvals) / max(min(tvals), 1e-99),
                "min_imf": min(imf_table, key=lambda r: r[f"L_tot_05_2_{mode}"])["imf"],
                "max_imf": max(imf_table, key=lambda r: r[f"L_tot_05_2_{mode}"])["imf"],
            }
        h0295 = [r["L_hmxb_02_95_slim"] for r in imf_table]
        t0295 = [r["L_tot_02_95_slim"] for r in imf_table]
        imf_spreads["hmxb_02_95_slim"] = {
            "min": min(h0295), "max": max(h0295), "ratio": max(h0295) / max(min(h0295), 1e-99),
        }
        imf_spreads["tot_xrb_02_95_slim"] = {
            "min": min(t0295), "max": max(t0295), "ratio": max(t0295) / max(min(t0295), 1e-99),
        }

    # 3. BPS systematic sensitivity (HMXB-only for rerun C_* + Total XRB for all C_* via baseline merge)
    bps_sens = {"popIII_hmxb": [], "popIII_tot": [], "emp_5em4": [], "top_pisn": [], "mist_lt2Msun": []}
    ref_p = summaries.get("A_int1_Z1em11")
    if ref_p:
        for name, s in sorted(summaries.items()):
            if name.startswith("C_popIII_"):
                vname = name.replace("C_popIII_", "")
                bps_sens["popIII_hmxb"].append({
                    "variant": vname,
                    "L_hmxb_05_2": s["L_hmxb_05_2_sc"], "err_hmxb_05_2": s["err_hmxb_05_2_sc"],
                    "ratio_to_fid": s["L_hmxb_05_2_sc"] / max(ref_p["L_hmxb_05_2_sc"], 1e-99),
                    "dex_shift": math.log10(max(s["L_hmxb_05_2_sc"], 1e-30) / max(ref_p["L_hmxb_05_2_sc"], 1e-30)),
                    "L_tot_05_2": s["L_tot_05_2_sc"],
                    "tot_dex_shift": math.log10(max(s["L_tot_05_2_sc"], 1e-30) / max(ref_p["L_tot_05_2_sc"], 1e-30)),
                })
        # Also populate full 24-variant Total XRB table (merging baseline where not rerun)
        seen_v = {r["variant"]: r for r in bps_sens["popIII_hmxb"]}
        if base_master and "bps_systematics" in base_master:
            for r in base_master["bps_systematics"].get("popIII", []):
                vname = r["variant"]
                if vname in seen_v:
                    s = summaries["C_popIII_" + vname]
                    bps_sens["popIII_tot"].append({
                        "variant": vname,
                        "L_tot_05_2": s["L_tot_05_2_sc"], "err_tot_05_2": s["err_tot_05_2_sc"],
                        "ratio_to_fid": s["L_tot_05_2_sc"] / max(ref_p["L_tot_05_2_sc"], 1e-99),
                        "dex_shift": math.log10(max(s["L_tot_05_2_sc"], 1e-30) / max(ref_p["L_tot_05_2_sc"], 1e-30)),
                        "L_hmxb_05_2": s["L_hmxb_05_2_sc"],
                        "hmxb_dex_shift": seen_v[vname]["dex_shift"],
                    })
                else:
                    bps_sens["popIII_tot"].append({
                        "variant": vname,
                        "L_tot_05_2": r["L_05_2"], "err_tot_05_2": r["err_05_2"],
                        "ratio_to_fid": r["ratio_to_fid"], "dex_shift": r["dex_shift"],
                        "L_hmxb_05_2": None, "hmxb_dex_shift": None,
                    })
        else:
            for r in bps_sens["popIII_hmxb"]:
                bps_sens["popIII_tot"].append({
                    "variant": r["variant"], "L_tot_05_2": r["L_tot_05_2"],
                    "dex_shift": r["tot_dex_shift"], "L_hmxb_05_2": r["L_hmxb_05_2"],
                    "hmxb_dex_shift": r["dex_shift"],
                })

    if base_master and "bps_systematics" in base_master:
        bps_sens["emp_5em4"] = base_master["bps_systematics"].get("emp_5em4", [])
        bps_sens["top_pisn"] = base_master["bps_systematics"].get("top_pisn", [])
        bps_sens["mist_lt2Msun"] = base_master["bps_systematics"].get("mist_lt2Msun", [])
    ref_t = summaries.get("B_popIII_top")
    if ref_t and any(k.startswith("C_top_") for k in summaries):
        bps_sens["top_pisn"] = []
        for name, s in sorted(summaries.items()):
            if name.startswith("C_top_"):
                bps_sens["top_pisn"].append({
                    "variant": name.replace("C_top_", ""),
                    "L_hmxb_05_2": s["L_hmxb_05_2_sc"],
                    "L_tot_05_2": s["L_tot_05_2_sc"],
                    "sn_PISN": s["sn_rate_per_Msun"]["PISN"],
                    "sn_PPISN": s["sn_rate_per_Msun"]["PPISN"],
                    "ratio_hmxb_to_fid": s["L_hmxb_05_2_sc"] / max(ref_t["L_hmxb_05_2_sc"], 1e-99),
                    "ratio_tot_to_fid": s["L_tot_05_2_sc"] / max(ref_t["L_tot_05_2_sc"], 1e-99),
                })

    # 4. Convergence tables (preserve baseline if E_conv_* not all rerun)
    conv = base_master.get("convergence", {"n_bin": [], "n_r": [], "popIII_table_check": {}}) if base_master else {
        "n_bin": [], "n_r": [], "popIII_table_check": {}
    }

    # 5. Unified Pop III HMXB-ONLY vs SNR-thermal vs IC-CMB comparison & absorption phase diagram
    z_grid = [6.0, 10.0, 15.0, 20.0, 25.0, 30.0]
    nh_grid = np.geomspace(1e19, 1e23, 25)
    n0_grid = [0.01, 0.1, 1.0, 10.0, 100.0]
    epse_grid = [1e-4, 3e-4, 1e-3, 2e-3, 5e-3, 1e-2]
    B_grid = [1e-9, 1e-7, 1e-5, 1e-4, 5e-4]

    channel_comp = {}
    fid_run = summaries["A_int1_Z1em11"]
    Ee = np.array(fid_run["E_edges_keV"])
    Ec = np.array(fid_run["E_cen_keV"])

    # IMF-level intrinsic comparison at z=20, n_H=1 cm^-3, B=1e-6 G, eps_e=2e-3, p=2.2
    imf_channels = []
    for imf_key, run_name in imf_map:
        if run_name not in summaries:
            continue
        s = summaries[run_name]
        snic = compute_popiii_snr_ic_for_imf(s, z=20.0, n_H=1.0, B_G=1e-6, eps_e=2e-3, p_inj=2.2)
        snic_hi = compute_popiii_snr_ic_for_imf(s, z=20.0, n_H=1.0, B_G=1e-6, eps_e=1e-2, p_inj=2.0, f_hn=0.3)
        imf_channels.append({
            "imf": imf_key,
            # HMXB-only (M_donor >= 5 Msun)
            "L_hmxb_05_2_slim": s["L_hmxb_05_2_sc"],
            "L_hmxb_05_2_cap": s["hmxb_edd_bands"]["cap"]["L_05_2"],
            "L_hmxb_05_2_uncap": s["hmxb_edd_bands"]["uncap"]["L_05_2"],
            # Total XRB (all donors >= 2 Msun) clearly labelled
            "L_tot_xrb_05_2_slim": s["L_tot_05_2_sc"],
            "L_tot_xrb_05_2_cap": s["tot_edd_bands"]["cap"]["L_05_2"],
            "L_tot_xrb_05_2_uncap": s["tot_edd_bands"]["uncap"]["L_05_2"],
            "hmxb_frac_05_2": s["hmxb_frac_05_2"],
            # SN channels
            "L_snr_05_2_n1": snic["L_snr_05_2"],
            "L_ic_05_2_epse2e3": snic["L_ic_05_2"],
            "L_snr_05_2_hn": snic_hi["L_snr_05_2"],
            "L_ic_05_2_epse1e2_hn": snic_hi["L_ic_05_2"],
            "L_mech_per_SFR": snic["L_mech_per_SFR"],
            "fX_snr_over_Lmech": snic["L_snr_05_2"] / max(snic["L_mech_per_SFR"], 1e-99),
            "fX_ic_over_Lmech": snic["L_ic_05_2"] / max(snic["L_mech_per_SFR"], 1e-99),
            "winner_intrinsic_hmxb": max(
                [("HMXB", s["L_hmxb_05_2_sc"]), ("SNR", snic["L_snr_05_2"]), ("IC-CMB", snic["L_ic_05_2"])],
                key=lambda x: x[1],
            )[0],
        })
    channel_comp["imf_at_z20_n1"] = imf_channels

    # Density & beta_e sweep at z=20 for Sal, Int-1, Top (HMXB-only primary + Total XRB labelled)
    n0_sweep = []
    for imf_key, run_name in [("sal", "A_sal_Z1em11"), ("int1", "A_int1_Z1em11"), ("top", "B_popIII_top")]:
        if run_name not in summaries:
            continue
        s = summaries[run_name]
        for n0 in n0_grid:
            for be in [0.1, 1.0]:
                res = compute_popiii_snr_ic_for_imf(s, z=20.0, n_H=n0, B_G=1e-6, eps_e=2e-3, p_inj=2.2, beta_e=be)
                n0_sweep.append({
                    "imf": imf_key, "n_H": n0, "beta_e": be,
                    "L_hmxb_05_2_slim": s["L_hmxb_05_2_sc"],
                    "L_hmxb_05_2_cap": s["hmxb_edd_bands"]["cap"]["L_05_2"],
                    "L_hmxb_01_2_slim": s["L_hmxb_01_2_sc"],
                    "L_hmxb_01_2_cap": s["hmxb_edd_bands"]["cap"]["L_01_2"],
                    "L_tot_xrb_05_2_slim": s["L_tot_05_2_sc"],
                    "L_snr_05_2": res["L_snr_05_2"],
                    "L_snr_01_2": res["L_snr_01_2"],
                    "L_ic_05_2": res["L_ic_05_2"],
                })
    channel_comp["n0_beta_sweep_z20"] = n0_sweep

    # Redshift x N_H dominance phase maps using HMXB-ONLY spectra (M_donor >= 5 Msun)!
    # Checks equal-N_H, differential (0.1*N_H SNR / 0 IC-CMB), optimistic SN (equal & diff),
    # and dense-gas n_H=100 cm^-3 (diff, slim & cap).
    phase_maps = {}
    for imf_key, run_name in [("int1", "A_int1_Z1em11"), ("sal", "A_sal_Z1em11"), ("top", "B_popIII_top")]:
        if run_name not in summaries:
            continue
        s = summaries[run_name]
        dL_hmxb = np.array(s["dLdE_hmxb_slim_sc"])
        dL_hmxb_cap = np.array(s["dLdE_hmxb_cap_sc"])
        dL_tot = np.array(s["dLdE_tot_slim_sc"])
        shape = (len(z_grid), len(nh_grid))
        win_eq = np.zeros(shape, dtype=int)         # 0=HMXB, 1=SNR, 2=IC-CMB
        win_diff = np.zeros(shape, dtype=int)
        win_eq_hi = np.zeros(shape, dtype=int)
        win_diff_hi = np.zeros(shape, dtype=int)
        win_diff_hi_cap = np.zeros(shape, dtype=int)
        win_diff_n100 = np.zeros(shape, dtype=int)
        win_diff_n100_cap = np.zeros(shape, dtype=int)
        spec_z20 = None
        for iz, zv in enumerate(z_grid):
            snic = compute_popiii_snr_ic_for_imf(s, z=zv, n_H=1.0, B_G=1e-6, eps_e=2e-3, p_inj=2.2)
            snic_hi = compute_popiii_snr_ic_for_imf(s, z=zv, n_H=1.0, B_G=1e-6, eps_e=1e-2, p_inj=2.0, f_hn=0.3)
            snic_n100 = compute_popiii_snr_ic_for_imf(s, z=zv, n_H=100.0, B_G=1e-6, eps_e=2e-3, p_inj=2.2)
            if zv == 20.0:
                spec_z20 = {
                    "E_cen": Ec.tolist(),
                    "HMXB": dL_hmxb.tolist(),
                    "HMXB_cap": dL_hmxb_cap.tolist(),
                    "Total_XRB": dL_tot.tolist(),
                    "SNR": snic["dLdE_snr"].tolist(),
                    "SNR_n100": snic_n100["dLdE_snr"].tolist(),
                    "IC_CMB": snic["dLdE_ic"].tolist(),
                    "IC_CMB_hi": snic_hi["dLdE_ic"].tolist(),
                }
            for inh, nh in enumerate(nh_grid):
                lh_eq = band_int(Ee, sim.attenuate_spectrum(Ec, dL_hmxb, nh, 0.0, 0.0, vt), 0.5, 2.0)
                lh_cap = band_int(Ee, sim.attenuate_spectrum(Ec, dL_hmxb_cap, nh, 0.0, 0.0, vt), 0.5, 2.0)

                ls_eq = band_int(Ee, sim.attenuate_spectrum(Ec, snic["dLdE_snr"], nh, 0.0, 0.0, vt), 0.5, 2.0)
                li_eq = band_int(Ee, sim.attenuate_spectrum(Ec, snic["dLdE_ic"], nh, 0.0, 0.0, vt), 0.5, 2.0)
                win_eq[iz, inh] = int(np.argmax([lh_eq, ls_eq, li_eq]))

                ls_df = band_int(Ee, sim.attenuate_spectrum(Ec, snic["dLdE_snr"], 0.1 * nh, 0.0, 0.0, vt), 0.5, 2.0)
                li_df = band_int(Ee, snic["dLdE_ic"], 0.5, 2.0)
                win_diff[iz, inh] = int(np.argmax([lh_eq, ls_df, li_df]))

                ls_hi = band_int(Ee, sim.attenuate_spectrum(Ec, snic_hi["dLdE_snr"], nh, 0.0, 0.0, vt), 0.5, 2.0)
                li_hi = band_int(Ee, sim.attenuate_spectrum(Ec, snic_hi["dLdE_ic"], nh, 0.0, 0.0, vt), 0.5, 2.0)
                win_eq_hi[iz, inh] = int(np.argmax([lh_eq, ls_hi, li_hi]))

                ls_hi_df = band_int(Ee, sim.attenuate_spectrum(Ec, snic_hi["dLdE_snr"], 0.1 * nh, 0.0, 0.0, vt), 0.5, 2.0)
                li_hi_df = band_int(Ee, snic_hi["dLdE_ic"], 0.5, 2.0)
                win_diff_hi[iz, inh] = int(np.argmax([lh_eq, ls_hi_df, li_hi_df]))
                win_diff_hi_cap[iz, inh] = int(np.argmax([lh_cap, ls_hi_df, li_hi_df]))

                ls_100_df = band_int(Ee, sim.attenuate_spectrum(Ec, snic_n100["dLdE_snr"], 0.1 * nh, 0.0, 0.0, vt), 0.5, 2.0)
                li_100_df = band_int(Ee, snic_n100["dLdE_ic"], 0.5, 2.0)
                win_diff_n100[iz, inh] = int(np.argmax([lh_eq, ls_100_df, li_100_df]))
                win_diff_n100_cap[iz, inh] = int(np.argmax([lh_cap, ls_100_df, li_100_df]))

        def _fracs(arr: np.ndarray) -> dict:
            n_tot = arr.size
            return {
                "HMXB": float(np.sum(arr == 0) / n_tot),
                "SNR": float(np.sum(arr == 1) / n_tot),
                "IC_CMB": float(np.sum(arr == 2) / n_tot),
            }

        phase_maps[imf_key] = {
            "z_grid": z_grid, "nh_grid": nh_grid.tolist(),
            "winner_equal_nh": win_eq.tolist(),
            "winner_diff_nh": win_diff.tolist(),
            "winner_equal_nh_optimistic_sn": win_eq_hi.tolist(),
            "winner_diff_nh_optimistic_sn": win_diff_hi.tolist(),
            "winner_diff_nh_optimistic_sn_cap": win_diff_hi_cap.tolist(),
            "winner_diff_nh_n100_slim": win_diff_n100.tolist(),
            "winner_diff_nh_n100_cap": win_diff_n100_cap.tolist(),
            "win_fracs": {
                "equal_nh": _fracs(win_eq),
                "diff_nh": _fracs(win_diff),
                "equal_nh_optimistic_sn": _fracs(win_eq_hi),
                "diff_nh_optimistic_sn": _fracs(win_diff_hi),
                "diff_nh_optimistic_sn_cap": _fracs(win_diff_hi_cap),
                "diff_nh_n100_slim": _fracs(win_diff_n100),
                "diff_nh_n100_cap": _fracs(win_diff_n100_cap),
            },
            "spec_z20": spec_z20,
        }
    channel_comp["phase_maps"] = phase_maps

    # (eps_e, B) sweep at z=20 & z=10 for Salpeter and Int-1 (HMXB-only primary + Total XRB labelled)
    eb_sweep = {}
    for imf_key, run_name in [("sal", "A_sal_Z1em11"), ("int1", "A_int1_Z1em11")]:
        if run_name not in summaries:
            continue
        s = summaries[run_name]
        mat = np.zeros((len(epse_grid), len(B_grid)))
        mat_z10 = np.zeros((len(epse_grid), len(B_grid)))
        for ib, bv in enumerate(B_grid):
            r20_base = compute_popiii_snr_ic_for_imf(s, z=20.0, n_H=1.0, B_G=bv, eps_e=1e-3, p_inj=2.0)
            r10_base = compute_popiii_snr_ic_for_imf(s, z=10.0, n_H=1.0, B_G=bv, eps_e=1e-3, p_inj=2.0)
            for ie, ee in enumerate(epse_grid):
                mat[ie, ib] = r20_base["L_ic_05_2"] * (ee / 1e-3)
                mat_z10[ie, ib] = r10_base["L_ic_05_2"] * (ee / 1e-3)
        eb_sweep[imf_key] = {
            "eps_e": epse_grid, "B_G": B_grid,
            "L_hmxb_05_2_slim": s["L_hmxb_05_2_sc"],
            "L_hmxb_05_2_cap": s["hmxb_edd_bands"]["cap"]["L_05_2"],
            "L_tot_xrb_05_2_slim": s["L_tot_05_2_sc"],
            "L_ic_z20_p2": mat.tolist(),
            "L_ic_z10_p2": mat_z10.tolist(),
        }
    channel_comp["eps_e_B_sweep"] = eb_sweep

    # Escape fraction curve vs N_H at primordial Z=0 (neutral vs ionized) vs Z=0.03 Zsun (HMXB-only!)
    esc_table = []
    dL_h0 = np.array(fid_run["dLdE_hmxb_slim_sc"])
    dL_t0 = np.array(fid_run["dLdE_tot_slim_sc"])
    l_h0_int = band_int(Ee, dL_h0, 0.5, 2.0)
    l_t0_int = band_int(Ee, dL_t0, 0.5, 2.0)
    snic20 = compute_popiii_snr_ic_for_imf(fid_run, z=20.0, n_H=1.0, B_G=1e-6, eps_e=2e-3, p_inj=2.2)
    l_s0_int = band_int(Ee, snic20["dLdE_snr"], 0.5, 2.0)
    l_i0_int = band_int(Ee, snic20["dLdE_ic"], 0.5, 2.0)
    for nh in [1e19, 1e20, 1e21, 3e21, 1e22, 3e22, 1e23]:
        esc_table.append({
            "N_H": nh,
            "fesc_hmxb_Z0": band_int(Ee, sim.attenuate_spectrum(Ec, dL_h0, nh, 0.0, 0.0, vt), 0.5, 2.0) / max(l_h0_int, 1e-99),
            "fesc_hmxb_Z0_ion": band_int(Ee, sim.attenuate_spectrum(Ec, dL_h0, nh, 0.0, 1.0, vt), 0.5, 2.0) / max(l_h0_int, 1e-99),
            "fesc_hmxb_Z003": band_int(Ee, sim.attenuate_spectrum(Ec, dL_h0, nh, 0.03, 0.0, vt), 0.5, 2.0) / max(l_h0_int, 1e-99),
            "fesc_tot_xrb_Z0": band_int(Ee, sim.attenuate_spectrum(Ec, dL_t0, nh, 0.0, 0.0, vt), 0.5, 2.0) / max(l_t0_int, 1e-99),
            "fesc_snr_Z0": band_int(Ee, sim.attenuate_spectrum(Ec, snic20["dLdE_snr"], nh, 0.0, 0.0, vt), 0.5, 2.0) / max(l_s0_int, 1e-99),
            "fesc_ic_Z0": band_int(Ee, sim.attenuate_spectrum(Ec, snic20["dLdE_ic"], nh, 0.0, 0.0, vt), 0.5, 2.0) / max(l_i0_int, 1e-99),
        })
    channel_comp["escape_fractions_05_2"] = esc_table

    # Critical binary fraction f_b,crit (HMXB-ONLY primary + Total-XRB labelled companion)
    # at z=20, differential N_H=1e22 (HMXB sees 1e22, SNR 1e21, IC-CMB 0)
    nh_ref = 1e22
    fb_crit_table = []
    for ik, rn in [("sal", "A_sal_Z1em11"), ("int1", "A_int1_Z1em11"), ("top", "B_popIII_top")]:
        s_i = summaries[rn]
        lh_slim_esc = band_int(Ee, sim.attenuate_spectrum(Ec, np.array(s_i["dLdE_hmxb_slim_sc"]), nh_ref, 0.0, 0.0, vt), 0.5, 2.0)
        lh_cap_esc = band_int(Ee, sim.attenuate_spectrum(Ec, np.array(s_i["dLdE_hmxb_cap_sc"]), nh_ref, 0.0, 0.0, vt), 0.5, 2.0)
        lt_slim_esc = band_int(Ee, sim.attenuate_spectrum(Ec, np.array(s_i["dLdE_tot_slim_sc"]), nh_ref, 0.0, 0.0, vt), 0.5, 2.0)
        lt_cap_esc = band_int(Ee, sim.attenuate_spectrum(Ec, np.array(s_i["dLdE_tot_cap_sc"]), nh_ref, 0.0, 0.0, vt), 0.5, 2.0)
        for n0 in n0_grid:
            res = compute_popiii_snr_ic_for_imf(s_i, z=20.0, n_H=n0, B_G=1e-6, eps_e=2e-3, p_inj=2.2)
            res_hi = compute_popiii_snr_ic_for_imf(s_i, z=20.0, n_H=n0, B_G=1e-6, eps_e=1e-2, p_inj=2.0, f_hn=0.3)
            ls_esc = band_int(Ee, sim.attenuate_spectrum(Ec, res["dLdE_snr"], 0.1 * nh_ref, 0.0, 0.0, vt), 0.5, 2.0)
            li_fid = band_int(Ee, res["dLdE_ic"], 0.5, 2.0)
            li_hi = band_int(Ee, res_hi["dLdE_ic"], 0.5, 2.0)
            fb_crit_table.append({
                "imf": ik, "n_H": n0,
                # HMXB-only (M_donor >= 5 Msun)
                "fb_crit_hmxb_snr_slim": 0.28 * ls_esc / max(lh_slim_esc, 1e-99),
                "fb_crit_hmxb_snr_cap": 0.28 * ls_esc / max(lh_cap_esc, 1e-99),
                "fb_crit_hmxb_ic_fid_slim": 0.28 * li_fid / max(lh_slim_esc, 1e-99),
                "fb_crit_hmxb_ic_hi_slim": 0.28 * li_hi / max(lh_slim_esc, 1e-99),
                "fb_crit_hmxb_ic_hi_cap": 0.28 * li_hi / max(lh_cap_esc, 1e-99),
                # Total XRB (all donors >= 2 Msun) clearly labelled
                "fb_crit_tot_xrb_snr_slim": 0.28 * ls_esc / max(lt_slim_esc, 1e-99),
                "fb_crit_tot_xrb_snr_cap": 0.28 * ls_esc / max(lt_cap_esc, 1e-99),
                "fb_crit_tot_xrb_ic_hi_slim": 0.28 * li_hi / max(lt_slim_esc, 1e-99),
            })
    channel_comp["fb_crit_z20_nh1e22_diff"] = fb_crit_table

    # Save master JSON results
    master = {
        "hmxb_definition": "Instantaneous donor mass M_donor >= 5 Msun (BH_HMXB_RLO + BH_HMXB_WIND + NS_HMXB_RLO + NS_HMXB_WIND); Total XRB includes all accreting donors down to M_ZAMS >= 2 Msun (PARSEC track floor).",
        "z_curves": z_curves,
        "z_curve_meta": z_curve_meta,
        "lehmer24_table7_05_8": LEHMER24_TABLE7,
        "imf_table": imf_table,
        "imf_spreads": imf_spreads,
        "bps_systematics": bps_sens,
        "convergence": conv,
        "channel_comparison": channel_comp,
    }
    with open(os.path.join(RES_DIR, "master_results.json"), "w") as f:
        json.dump(master, f, indent=2)

    # Save SSP & Comptonization breakdown for key runs (HMXB-only + Total XRB)
    key_details = {}
    for rn in [
        "A_int1_Z1em11", "A_sal_Z1em11", "B_popIII_top", "B_popIII_int2",
        "B_popIII_int05", "B_popIII_int0", "B_popIII_logflat5",
        "A_int1_Z5em4", "F_kroupa_qflat_Z1em11", "F_kroupa_qflat_Z1em4",
        "F_kroupa_qflat_Z5em4", "F_kroupa_qflat_Z2em2",
    ]:
        if rn in summaries:
            s = summaries[rn]
            key_details[rn] = {
                "T_cen_Myr": s["T_cen_Myr"],
                "n_xrb": s["n_xrb"], "n_hmxb": s["n_hmxb"],
                "hmxb_ssp_05_2": s["hmxb_ssp_05_2"],
                "hmxb_ssp_05_8": s["hmxb_ssp_05_8"],
                "hmxb_sfh_05_2": s["hmxb_sfh_05_2"],
                "hmxb_sfh_05_8": s["hmxb_sfh_05_8"],
                "hmxb_sfh_05_8_mcd": s["hmxb_sfh_05_8_mcd"],
                "hmxb_sc_sens": s["hmxb_sc_sens"],
                "tot_ssp_05_2": s["tot_ssp_05_2"],
                "tot_ssp_05_8": s["tot_ssp_05_8"],
                "tot_sfh_05_2": s["tot_sfh_05_2"],
                "tot_sfh_05_8": s["tot_sfh_05_8"],
                "tot_sfh_05_8_mcd": s["tot_sfh_05_8_mcd"],
                "tot_sc_sens": s["tot_sc_sens"],
                "chan_05_2": s["chan_05_2"],
                "sn_rate_per_Msun": s["sn_rate_per_Msun"],
                "sn_mej_mean_Msun": s["sn_mej_mean_Msun"],
            }
    with open(os.path.join(RES_DIR, "key_sfh_and_chan.json"), "w") as f:
        json.dump(key_details, f, indent=2)

    # -------------------------------------------------------------------------
    # Figures (HMXB-only primary, clearly labelled vs Total XRB where shown!)
    # -------------------------------------------------------------------------
    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.25})

    # Fig 1: HMXB-only Metallicity curves (well-sampled only) + Pop III HMXB-only IMF comparison vs GJ25
    fig, axes = plt.subplots(1, 2, figsize=(13.2, 5.3))
    ax = axes[0]
    styles = [
        ("A_int1_Z", "Int-1 random_imf (HMXB 0.5–2)", "#1f77b4", "o", "-"),
        ("C_qflat_int1_Z", "Int-1 sana_qflat (HMXB 0.5–2)", "#ff7f0e", "s", "--"),
        ("F_sal_qflat_Z", "Salpeter sana_qflat (HMXB 0.5–2, 3 Z)", "#2ca02c", "^", "-"),
        ("A_sal_Z", "Salpeter random_imf (HMXB 0.5–2)", "#8c564b", "v", ":"),
        ("F_kroupa_qflat_Z", "Kroupa sana_qflat (HMXB 0.5–8)", "#d62728", "D", "-"),
    ]
    for key, lbl, col, mk, ls in styles:
        if key not in z_curves:
            continue
        pts = z_curves[key]
        zv = np.array([max(p["Z"], 1e-7) / 0.02 for p in pts])
        if "0.5–8" in lbl:
            yv = np.array([p["L_hmxb_05_8"] if p["L_hmxb_05_8"] is not None else np.nan for p in pts])
            ye = np.array([p["err_hmxb_05_8"] if p["err_hmxb_05_8"] is not None else 0.0 for p in pts])
        else:
            yv = np.array([p["L_hmxb_05_2"] for p in pts])
            ye = np.array([p["err_hmxb_05_2"] if p["err_hmxb_05_2"] is not None else 0.0 for p in pts])
        mask = np.isfinite(yv) & (yv > 0)
        if np.any(ye[mask] > 0):
            ax.errorbar(zv[mask], yv[mask], yerr=ye[mask], color=col, marker=mk, ls=ls, label=lbl, capsize=2)
        else:
            ax.plot(zv[mask], yv[mask], color=col, marker=mk, ls=ls, label=lbl)
    lz = np.array([r[0] for r in LEHMER24_TABLE7])
    ly = 10.0 ** np.array([r[1] for r in LEHMER24_TABLE7])
    ly_hi = 10.0 ** np.array([r[1] + r[2] for r in LEHMER24_TABLE7])
    ly_lo = 10.0 ** np.array([r[1] - r[3] for r in LEHMER24_TABLE7])
    ax.fill_between(lz, ly_lo, ly_hi, color="gray", alpha=0.18, label="Lehmer+24 T7 (0.5–8 keV, 68%)")
    ax.plot(lz, ly, color="k", ls=":", lw=1.8)
    ax.axvline(0.03, color="purple", ls="--", lw=1, alpha=0.7)
    ax.text(0.033, 1.5e39, "0.03 Z$_\\odot$", color="purple", fontsize=8.5, rotation=90)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel(r"$Z / Z_\odot$ ($Z_\odot=0.02$; leftmost point $= Z=10^{-11}$ Pop III)")
    ax.set_ylabel(r"$L_{\rm HMXB} / \mathrm{SFR}$ [erg s$^{-1}$ (M$_\odot$ yr$^{-1}$)$^{-1}$]")
    ax.set_title(r"HMXB-Only ($M_{\rm donor}\geq 5\,M_\odot$) Metallicity Curves")
    ax.set_ylim(1e38, 1e43)
    ax.legend(fontsize=7.6, loc="lower left")

    ax = axes[1]
    labels = [r["imf"] for r in imf_table]
    x = np.arange(len(labels))
    y_h_slim = np.array([r["L_hmxb_05_2_slim"] for r in imf_table])
    y_h_cap = np.array([r["L_hmxb_05_2_cap"] for r in imf_table])
    y_h_unc = np.array([r["L_hmxb_05_2_uncap"] for r in imf_table])
    y_h_0295 = np.array([r["L_hmxb_02_95_slim"] for r in imf_table])
    y_t_slim = np.array([r["L_tot_05_2_slim"] for r in imf_table])
    y_gj = np.array([r["GJ25_02_95"] if r["GJ25_02_95"] else np.nan for r in imf_table])
    ax.bar(x - 0.18, y_h_slim, width=0.34, color="#1f77b4", label=r"SEVN HMXB 0.5–2 keV (slim)")
    ax.errorbar(x - 0.18, y_h_slim, yerr=[np.maximum(0, y_h_slim - y_h_cap), np.maximum(0, y_h_unc - y_h_slim)],
                fmt="none", ecolor="k", capsize=3, lw=1.2, label="HMXB cap / uncap bracket")
    ax.scatter(x - 0.18, y_t_slim, marker="o", s=40, facecolors="none", edgecolors="#ff7f0e", lw=1.6, zorder=6,
               label="SEVN Total XRB 0.5–2 (incl. 2–5 M$_\\odot$)")
    ax.bar(x + 0.18, y_h_0295, width=0.34, color="#6baed6", alpha=0.82, label="SEVN HMXB 0.2–95.65 keV (slim)")
    ax.scatter(x + 0.18, y_gj, marker="*", s=110, color="#d62728", zorder=6, label="Gessey-Jones+25 T1 (0.2–95.65)")
    ax.set_yscale("log"); ax.set_xticks(x); ax.set_xticklabels(labels, rotation=20)
    ax.set_ylabel(r"$L_X / \mathrm{SFR}$ [erg s$^{-1}$ (M$_\odot$ yr$^{-1}$)$^{-1}$]")
    ax.set_title(r"Pop III ($Z=10^{-11}$) HMXB vs Total XRB & GJ25")
    ax.set_ylim(2e39, 1e43)
    ax.legend(fontsize=7.3, loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig1_metallicity_and_imf.png"), dpi=160)
    plt.close(fig)

    # Fig 2: HMXB-only SSP delay-time curves + BPS systematic tornado chart
    fig, axes = plt.subplots(1, 2, figsize=(13.4, 5.4))
    ax = axes[0]
    for rn, lbl, col in [
        ("A_int1_Z1em11", "Pop III Int-1 HMXB (0.5–2)", "#1f77b4"),
        ("A_sal_Z1em11", "Pop III Sal HMXB (0.5–2)", "#2ca02c"),
        ("B_popIII_top", "Pop III Top HMXB (0.5–2)", "#9467bd"),
        ("A_int1_Z5em4", r"0.025 Z$_\odot$ Int-1 HMXB (0.5–2)", "#ff7f0e"),
        ("F_kroupa_qflat_Z2em2", r"1 Z$_\odot$ Kroupa qflat HMXB (0.5–8)", "#d62728"),
    ]:
        if rn not in summaries:
            continue
        s = summaries[rn]
        tc = np.array(s["T_cen_Myr"])
        yy = np.array(s["hmxb_ssp_05_8"] if "0.5–8" in lbl else s["hmxb_ssp_05_2"])
        m = (yy > 0) & (tc <= 1000.0)
        ax.plot(tc[m], yy[m], marker="o", ms=3.5, color=col, label=lbl)
    # Dashed Total-XRB tail for Pop III Sal & Int-1 to show 2-5 Msun LMXB contribution >100 Myr
    for rn, lbl, col in [
        ("A_int1_Z1em11", "Pop III Int-1 Total XRB", "#1f77b4"),
        ("A_sal_Z1em11", "Pop III Sal Total XRB", "#2ca02c"),
    ]:
        s = summaries[rn]
        tc = np.array(s["T_cen_Myr"])
        yy = np.array(s["tot_ssp_05_2"])
        m = (yy > 0) & (tc <= 1000.0)
        ax.plot(tc[m], yy[m], ls="--", alpha=0.55, color=col, label=lbl)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("SSP age $t$ [Myr]")
    ax.set_ylabel(r"$L_X(t) / M_\star$ [erg s$^{-1}$ M$_\odot^{-1}$]")
    ax.set_title(r"SSP Delay-Time Evolution: HMXB ($M_{\rm donor}\geq 5\,M_\odot$) vs Total XRB")
    ax.set_ylim(1e30, 1e37)
    ax.legend(fontsize=7.4, loc="lower left")

    ax = axes[1]
    if bps_sens["popIII_hmxb"] and len(bps_sens["popIII_hmxb"]) >= 10:
        vars_p = sorted(bps_sens["popIII_hmxb"], key=lambda r: r["dex_shift"])
        names = [v["variant"] for v in vars_p]
        dex_h = [v["dex_shift"] for v in vars_p]
        dex_t = [v["tot_dex_shift"] for v in vars_p]
        yy = np.arange(len(names))
        cols = ["#d62728" if d < 0 else "#1f77b4" for d in dex_h]
        ax.barh(yy, dex_h, color=cols, alpha=0.85, height=0.65, label="HMXB-only")
        ax.scatter(dex_t, yy, marker="d", s=24, color="k", zorder=5, label="Total XRB")
        ax.axvline(0.0, color="k", lw=1)
        ax.set_yticks(yy); ax.set_yticklabels(names, fontsize=8.0)
        ax.set_xlabel(r"$\Delta \log_{10}(L_{0.5\text{–}2}/\mathrm{SFR})$ vs fiducial Pop III Int-1 [dex]")
        ax.set_title("Pop III BPS Sensitivity: HMXB-Only vs Total XRB")
        ax.legend(fontsize=8, loc="lower right")
    else:
        vars_p = sorted(bps_sens["popIII_tot"], key=lambda r: r["dex_shift"])
        names = [v["variant"] for v in vars_p]
        dex = [v["dex_shift"] for v in vars_p]
        yy = np.arange(len(names))
        cols = ["#d62728" if d < 0 else "#1f77b4" for d in dex]
        ax.barh(yy, dex, color=cols, alpha=0.85)
        ax.axvline(0.0, color="k", lw=1)
        ax.set_yticks(yy); ax.set_yticklabels(names, fontsize=7.8)
        ax.set_xlabel(r"$\Delta \log_{10}(L_{\rm tot,0.5\text{–}2}/\mathrm{SFR})$ vs fiducial Pop III Int-1 [dex]")
        ax.set_title("Pop III Total-XRB BPS Parameter Sensitivity (SEVN v2.17.5)")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig2_sfh_and_bps_systematics.png"), dpi=160)
    plt.close(fig)

    # Fig 3: Pop III HMXB-only spectra & Verner+1996 escape fraction vs N_H
    fig, axes = plt.subplots(1, 2, figsize=(12.8, 5.2))
    sp = phase_maps["int1"]["spec_z20"]
    E_c = np.array(sp["E_cen"])
    ax = axes[0]
    ax.plot(E_c, E_c * np.array(sp["HMXB"]), color="#1f77b4", lw=2.1, label=r"HMXB ($M_{\rm donor}\geq 5\,M_\odot$, Int-1)")
    ax.plot(E_c, E_c * np.array(sp["Total_XRB"]), color="#1f77b4", ls=":", lw=1.5, alpha=0.75, label="Total XRB (all donors $\\geq 2\\,M_\\odot$)")
    ax.plot(E_c, E_c * np.array(sp["SNR"]), color="#ff7f0e", lw=2, label=r"Thermal SNR ($n_0=1$, $z=20$)")
    ax.plot(E_c, E_c * np.array(sp["IC_CMB"]), color="#2ca02c", lw=2, label=r"IC-CMB ($\epsilon_e=2\times10^{-3}, p=2.2$)")
    ax.plot(E_c, E_c * np.array(sp["IC_CMB_hi"]), color="#2ca02c", ls="--", lw=1.6, label=r"IC-CMB ($\epsilon_e=10^{-2}, p=2.0, f_{\rm HN}=0.3$)")
    ax.axvspan(0.5, 2.0, color="gray", alpha=0.14, label="0.5–2 keV band")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(0.05, 50.0); ax.set_ylim(1e35, 1e43)
    ax.set_xlabel("Rest-frame Photon Energy $E$ [keV]")
    ax.set_ylabel(r"$E\,L_E / \mathrm{SFR}$ [erg s$^{-1}$ (M$_\odot$ yr$^{-1}$)$^{-1}$]")
    ax.set_title(r"Pop III Int-1 Intrinsic Spectra at $z=20$")
    ax.legend(fontsize=7.6, loc="lower left")

    ax = axes[1]
    nhs = np.array([r["N_H"] for r in esc_table])
    ax.plot(nhs, [r["fesc_hmxb_Z0"] for r in esc_table], "o-", color="#1f77b4", label="HMXB (primordial neutral)")
    ax.plot(nhs, [r["fesc_hmxb_Z0_ion"] for r in esc_table], "o--", color="#1f77b4", alpha=0.65, label="HMXB (HII+HeII ionized)")
    ax.plot(nhs, [r["fesc_hmxb_Z003"] for r in esc_table], "s:", color="#9467bd", label=r"HMXB ($0.03\,Z_\odot$ neutral)")
    ax.plot(nhs, [r["fesc_snr_Z0"] for r in esc_table], "^-", color="#ff7f0e", label="Thermal SNR (primordial neutral)")
    ax.plot(nhs, [r["fesc_ic_Z0"] for r in esc_table], "D-", color="#2ca02c", label="IC-CMB (primordial neutral)")
    ax.set_xscale("log"); ax.set_ylim(-0.03, 1.05)
    ax.set_xlabel(r"Host Column Density $N_H$ [cm$^{-2}$]")
    ax.set_ylabel("0.5–2 keV Escape Fraction")
    ax.set_title("Verner+1996 Host-Halo Photoabsorption (0.5–2 keV)")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig3_popiii_spectra_and_absorption.png"), dpi=160)
    plt.close(fig)

    # Fig 4: HMXB-ONLY luminosity ratios & recomputed critical Pop III binary fraction f_b,crit
    fig, axes = plt.subplots(1, 3, figsize=(16.8, 5.0))
    nh_arr = np.array(phase_maps["top"]["nh_grid"])
    z_arr = np.array(phase_maps["top"]["z_grid"])

    # Panel 1: Top-heavy HMXB-only log10(L_SNR,esc / L_HMXB,esc) (n_0=1, diff. 0.1*N_H, f_b=0.28)
    s_top = summaries["B_popIII_top"]
    dL_h_top = np.array(s_top["dLdE_hmxb_slim_sc"])
    rat_snr = np.zeros((len(z_arr), len(nh_arr)))
    for iz, zv in enumerate(z_arr):
        snic = compute_popiii_snr_ic_for_imf(s_top, z=float(zv), n_H=1.0, B_G=1e-6, eps_e=2e-3, p_inj=2.2)
        for inh, nh in enumerate(nh_arr):
            lh = band_int(Ee, sim.attenuate_spectrum(Ec, dL_h_top, nh, 0.0, 0.0, vt), 0.5, 2.0)
            ls = band_int(Ee, sim.attenuate_spectrum(Ec, snic["dLdE_snr"], 0.1 * nh, 0.0, 0.0, vt), 0.5, 2.0)
            rat_snr[iz, inh] = math.log10(max(ls, 1e-99) / max(lh, 1e-99))
    im1 = axes[0].pcolormesh(np.log10(nh_arr), z_arr, rat_snr, cmap="coolwarm", vmin=-3.0, vmax=0.0, shading="nearest")
    cs1 = axes[0].contour(np.log10(nh_arr), z_arr, rat_snr, levels=[-2.5, -2.0, -1.5, -1.0], colors="k", linewidths=0.8)
    axes[0].clabel(cs1, inline=True, fontsize=8, fmt="%.1f")
    axes[0].set_xlabel(r"$\log_{10}(N_H / \mathrm{cm}^{-2})$")
    axes[0].set_ylabel("Redshift $z$")
    axes[0].set_title(r"Top-heavy HMXB: $\log_{10}(L_{\rm SNR,esc}/L_{\rm HMXB,esc})$" "\n" r"($n_0=1$, diff. $0.1N_H$, $f_b=0.28$)", fontsize=9.3)
    fig.colorbar(im1, ax=axes[0], label="dex (0 = parity)", pad=0.03, fraction=0.046)

    # Panel 2: Salpeter HMXB-only log10(L_IC,esc / L_HMXB,esc) (optimistic SN, diff. N_H=0, f_b=0.28)
    s_sal = summaries["A_sal_Z1em11"]
    dL_h_sal = np.array(s_sal["dLdE_hmxb_slim_sc"])
    rat_ic = np.zeros((len(z_arr), len(nh_arr)))
    for iz, zv in enumerate(z_arr):
        snic_hi = compute_popiii_snr_ic_for_imf(s_sal, z=float(zv), n_H=1.0, B_G=1e-6, eps_e=1e-2, p_inj=2.0, f_hn=0.3)
        li0 = band_int(Ee, snic_hi["dLdE_ic"], 0.5, 2.0)
        for inh, nh in enumerate(nh_arr):
            lh = band_int(Ee, sim.attenuate_spectrum(Ec, dL_h_sal, nh, 0.0, 0.0, vt), 0.5, 2.0)
            rat_ic[iz, inh] = math.log10(max(li0, 1e-99) / max(lh, 1e-99))
    im2 = axes[1].pcolormesh(np.log10(nh_arr), z_arr, rat_ic, cmap="coolwarm", vmin=-3.0, vmax=0.0, shading="nearest")
    cs2 = axes[1].contour(np.log10(nh_arr), z_arr, rat_ic, levels=[-1.5, -1.0, -0.5, 0.0], colors="k", linewidths=0.8)
    axes[1].clabel(cs2, inline=True, fontsize=8, fmt="%.1f")
    axes[1].set_xlabel(r"$\log_{10}(N_H / \mathrm{cm}^{-2})$")
    axes[1].set_ylabel("Redshift $z$")
    axes[1].set_title(r"Salpeter HMXB: $\log_{10}(L_{\rm IC,esc}/L_{\rm HMXB,esc})$" "\n" r"($\epsilon_e=10^{-2},p=2.0,f_{\rm HN}=0.3$, diff. $N_H=0$)", fontsize=9.3)
    fig.colorbar(im2, ax=axes[1], label="dex (0 = parity)", pad=0.03, fraction=0.046)

    # Panel 3: Recomputed HMXB-only critical binary fraction f_b,crit (z=20, diff. N_H=1e22)
    ax3 = axes[2]
    for ik, col in [("sal", "#2ca02c"), ("int1", "#1f77b4"), ("top", "#9467bd")]:
        rows_i = [r for r in fb_crit_table if r["imf"] == ik]
        ns = [r["n_H"] for r in rows_i]
        ax3.plot(ns, [r["fb_crit_hmxb_snr_slim"] for r in rows_i], marker="o", color=col, ls="-", label=f"{ik} SNR vs HMXB slim")
        if ik in ("sal", "top"):
            ax3.plot(ns, [r["fb_crit_hmxb_snr_cap"] for r in rows_i], marker="s", color=col, ls="--", alpha=0.8, label=f"{ik} SNR vs HMXB cap")
        if ik == "sal":
            ax3.plot(ns, [r["fb_crit_hmxb_ic_hi_slim"] for r in rows_i], color=col, ls=":", lw=1.8, label="sal IC_hi vs HMXB slim")
    ax3.axhline(0.28, color="k", ls="-.", lw=1.1, label="fiducial $f_b=0.28$")
    ax3.set_xscale("log"); ax3.set_yscale("log")
    ax3.set_ylim(1e-4, 1.0)
    ax3.set_xlabel(r"Ambient Density $n_H$ [cm$^{-3}$]")
    ax3.set_ylabel(r"Parity Binary Fraction $f_{b,\mathrm{crit}}$ (HMXB-only)")
    ax3.set_title(r"HMXB–SN Parity Threshold ($z=20$, diff. $N_H=10^{22}$)", fontsize=9.3)
    ax3.legend(fontsize=6.9, loc="lower right")
    fig.subplots_adjust(left=0.055, right=0.985, bottom=0.14, top=0.80, wspace=0.45)
    fig.suptitle(r"Pop III 0.5–2 keV HMXB-Only ($M_{\rm donor}\geq 5\,M_\odot$) Channel Ratios & Parity $f_{b,\mathrm{crit}}$", y=0.96, fontsize=12)
    fig.savefig(os.path.join(FIG_DIR, "fig4_channel_dominance_phase.png"), dpi=160, bbox_inches="tight")
    plt.close(fig)

    print(f"[OK] Wrote {csv_path}, master_results.json, key_sfh_and_chan.json, and 4 figures.")
    print("=== QUICK HMXB-ONLY vs TOTAL-XRB SUMMARY ===")
    for r in imf_table:
        gj = f"{r['GJ25_02_95']:.2e}" if r["GJ25_02_95"] else "n/a"
        print(
            f"  IMF {r['imf']:8s}: HMXB 0.5-2={r['L_hmxb_05_2_slim']:.3e} (cap {r['L_hmxb_05_2_cap']:.2e}, uncap {r['L_hmxb_05_2_uncap']:.2e}) "
            f"| Tot 0.5-2={r['L_tot_05_2_slim']:.3e} ({100*r['hmxb_frac_05_2']:4.1f}% HMXB) "
            f"| HMXB 0.2-95={r['L_hmxb_02_95_slim']:.3e} vs GJ25={gj}"
        )


if __name__ == "__main__":
    main()
