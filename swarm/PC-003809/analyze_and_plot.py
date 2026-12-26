"""
PC-003809: Post-processing, Verner+1996 host absorption, unified HMXB + SNR-thermal +
IC-CMB channel comparison, dominance phase diagrams, convergence summary, and figures.
Reads JSONs from .tmp/PC-003809/runs/ (or $PC003809_RUNS) and writes compact outputs
to submission/PC-003809/results/ and submission/PC-003809/figures/.
"""

from __future__ import annotations

import csv
import json
import math
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
RUNS_DIR = os.environ.get("PC003809_RUNS", os.path.join(ROOT, ".tmp", "PC-003809", "runs"))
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


def summarize_run(d: dict, vt: dict, f_sc: float = 0.15, gamma_c: float = 1.8) -> dict:
    cfg = d["config"]
    st = d["stats"]
    M = float(st["M_total_formed"])
    Ee = np.array(d["E_edges_keV"])
    Ec = np.sqrt(Ee[:-1] * Ee[1:])
    Te = np.array(d["T_edges_Myr"])

    dLdE_edd_t = np.array(d["dLdE_edd_flat"]).reshape(3, 24, 60) / M  # [edd, t, E] in erg/s/keV/(Msun/yr)
    dLdE_chan_t = np.array(d["dLdE_chan_flat"]).reshape(6, 24, 60) / M
    dLdE_edd = dLdE_edd_t.sum(axis=1)  # [3, 60]
    dLdE_chan = dLdE_chan_t.sum(axis=1)  # [6, 60]

    # Apply SIMPL Comptonization to all 3 Eddington modes
    dLdE_edd_sc = sim.apply_simpl_comptonization(Ee, dLdE_edd, f_sc=f_sc, gamma_c=gamma_c)
    dLdE_slim_t_sc = sim.apply_simpl_comptonization(Ee, dLdE_edd_t[1], f_sc=f_sc, gamma_c=gamma_c)

    # Jackknife errors (slim + fiducial SIMPL & pure MCD)
    jm = np.array(d["jack_mass"])
    l052_sc, e052_sc = jackknife_err(np.array(d["jack_05_2_sc"]), jm)
    l052_no, e052_no = jackknife_err(np.array(d["jack_05_2_no"]), jm)
    l058_sc, e058_sc = jackknife_err(np.array(d["jack_05_8_sc"]), jm)
    l012_sc, e012_sc = jackknife_err(np.array(d["jack_01_2_sc"]), jm)
    l210_sc, e210_sc = jackknife_err(np.array(d["jack_2_10_sc"]), jm)
    lbol, ebol = jackknife_err(np.array(d["jack_bol"]), jm)

    # SFH constant-SFR windows (0 -> exact T_sfh via fractional bin overlap)
    sfh_05_2 = {}
    sfh_05_8 = {}
    for t_win in [10.0, 30.0, 100.0, 300.0, 1000.0]:
        frac = np.clip((t_win - Te[:-1]) / (Te[1:] - Te[:-1]), 0.0, 1.0)
        if np.any(frac > 0.0):
            sp = (dLdE_slim_t_sc * frac[:, None]).sum(axis=0)
            sfh_05_2[str(int(t_win))] = band_int(Ee, sp, 0.5, 2.0)
            sfh_05_8[str(int(t_win))] = band_int(Ee, sp, 0.5, 8.0)

    # SSP L_X(t)/M_star [erg/s/Msun] = int_{t_bin} dL * dt_yr / (dt_bin_yr * 1e6 * 3.15576e7? No!)
    # Careful unit check: dLdE_edd_t is [erg/s/keV * yr / Msun], so dividing by dt_bin_yr gives
    # instantaneous luminosity per Msun [erg/s/keV / Msun]!
    dt_Myr = np.diff(Te)
    ssp_05_2 = [band_int(Ee, dLdE_slim_t_sc[it], 0.5, 2.0) / (dt_Myr[it] * 1e6) for it in range(len(dt_Myr))]
    ssp_05_8 = [band_int(Ee, dLdE_slim_t_sc[it], 0.5, 8.0) / (dt_Myr[it] * 1e6) for it in range(len(dt_Myr))]

    # SN summary (bin + sin per Msun formed)
    sn_cnt = np.array(d["sn_count_flat"]).reshape(2, 7, 24) / M
    sn_mej = np.array(d["sn_mej_flat"]).reshape(2, 7, 24) / M
    sn_mhe = np.array(d["sn_mhe_sum_flat"]).reshape(2, 7, 24) / M
    sn_ep = np.array(d["sn_ep_pisn_flat"]).reshape(2, 7, 24) / M
    sn_tot = sn_cnt.sum(axis=(0, 2))
    sn_mej_tot = sn_mej.sum(axis=(0, 2))
    sn_ep_tot = float(sn_ep[:, 5, :].sum())
    sn_by_cat = {SN_CATS[i]: float(sn_tot[i]) for i in range(7)}
    sn_mej_mean = {SN_CATS[i]: (float(sn_mej_tot[i] / sn_tot[i]) if sn_tot[i] > 0 else 0.0) for i in range(7)}

    # Channel 0.5-2 keV breakdown (with SIMPL)
    chan_05_2 = {}
    for ic, cn in enumerate(CHAN_NAMES):
        sp = sim.apply_simpl_comptonization(Ee, dLdE_chan[ic], f_sc=f_sc, gamma_c=gamma_c)
        chan_05_2[cn] = band_int(Ee, sp, 0.5, 2.0)

    # Comptonization sensitivity for slim
    sc_sens = {}
    for (fs, gc) in [(0.0, 1.8), (0.15, 1.8), (0.30, 1.7), (0.30, 2.2), (0.50, 1.8)]:
        sp = sim.apply_simpl_comptonization(Ee, dLdE_edd[1], f_sc=fs, gamma_c=gc)
        sc_sens[f"f{fs}_g{gc}"] = {
            "L_05_2": band_int(Ee, sp, 0.5, 2.0),
            "L_05_8": band_int(Ee, sp, 0.5, 8.0),
            "L_02_95": band_int(Ee, sp, 0.2, 95.65),
        }

    # Eddington mode band table (with fiducial SIMPL)
    edd_bands = {}
    for em, en in enumerate(EDD_NAMES):
        edd_bands[en] = {
            "L_05_2": band_int(Ee, dLdE_edd_sc[em], 0.5, 2.0),
            "L_01_2": band_int(Ee, dLdE_edd_sc[em], 0.1, 2.0),
            "L_05_8": band_int(Ee, dLdE_edd_sc[em], 0.5, 8.0),
            "L_2_10": band_int(Ee, dLdE_edd_sc[em], 2.0, 10.0),
            "L_02_95": band_int(Ee, dLdE_edd_sc[em], 0.2, 95.65),
            "L_05_2_mcd": band_int(Ee, dLdE_edd[em], 0.5, 2.0),
        }

    return {
        "config": cfg,
        "stats": st,
        "M_total_formed": M,
        "L_05_2_sc": l052_sc, "err_05_2_sc": e052_sc,
        "L_05_2_mcd": l052_no, "err_05_2_mcd": e052_no,
        "L_05_8_sc": l058_sc, "err_05_8_sc": e058_sc,
        "L_01_2_sc": l012_sc, "err_01_2_sc": e012_sc,
        "L_2_10_sc": l210_sc, "err_2_10_sc": e210_sc,
        "L_bol": lbol, "err_bol": ebol,
        "edd_bands": edd_bands,
        "chan_05_2": chan_05_2,
        "sc_sens": sc_sens,
        "sfh_05_2": sfh_05_2,
        "sfh_05_8": sfh_05_8,
        "T_cen_Myr": np.sqrt(Te[:-1] * Te[1:]).tolist(),
        "ssp_05_2": ssp_05_2,
        "ssp_05_8": ssp_05_8,
        "sn_rate_per_Msun": sn_by_cat,
        "sn_mej_mean_Msun": sn_mej_mean,
        "sn_ep_pisn_erg_per_Msun": sn_ep_tot,
        "sn_pisn_mhe": (np.array(d["sn_pisn_mhe"]) / M).tolist(),
        "dLdE_slim_sc": dLdE_edd_sc[1].tolist(),
        "dLdE_cap_sc": dLdE_edd_sc[0].tolist(),
        "dLdE_uncap_sc": dLdE_edd_sc[2].tolist(),
        "E_edges_keV": Ee.tolist(),
        "E_cen_keV": Ec.tolist(),
    }


_SNR_CACHE: dict = {}
_IC_CACHE: dict = {}


def _cached_snr(E_sn, m_e, n_h, z, Ec, Ee, beta_e):
    key = (round(E_sn, -48), round(m_e, 3), n_h, z, beta_e)
    if key not in _SNR_CACHE:
        _SNR_CACHE[key] = sim.compute_snr_thermal_yield(E_sn, m_e, n_h, z, Ec, Ee,
                                                        beta_e=beta_e, n_t=640, n_r_sedov=120)["dErad_dE"]
    return _SNR_CACHE[key]


def _cached_ic(E_sn, z, B_G, n_h_ic, eps_e, p_inj, Ec, Ee):
    key = (z, B_G, n_h_ic, eps_e, p_inj)
    if key not in _IC_CACHE:
        # IC-CMB spectrum scales STRICTLY linearly with E_sn (total injected electron energy = eps_e * E_sn)!
        _IC_CACHE[key] = sim.compute_ic_cmb_yield(1e51, z, B_G, n_h_ic, Ec, Ee,
                                                  eps_e=eps_e, p_inj=p_inj, n_gamma=480, n_eps_cmb=60)["dErad_dE"]
    return _IC_CACHE[key] * (E_sn / 1e51)


def compute_popiii_snr_ic_for_imf(s: dict, z: float, n_H: float, B_G: float,
                                  eps_e: float = 2e-3, p_inj: float = 2.2,
                                  beta_e: float = 1.0, f_hn: float = 0.0,
                                  include_dc: bool = False) -> dict:
    """
    Compute exact Pop III SNR-thermal and IC-CMB spectra [erg/s/keV / (Msun/yr)] using
    the SAME SEVN remnant/SN counts & ejecta masses as the HMXB population!
    Unit check: E_rad [erg/keV per SN] * N_SN [per Msun formed] / YR_SEC [s/yr]
      = [erg/s/keV / (Msun/yr)]! EXACT!
    """
    Ee = np.array(s["E_edges_keV"])
    Ec = np.array(s["E_cen_keV"])
    rates = s["sn_rate_per_Msun"]
    mej = s["sn_mej_mean_Msun"]

    dL_snr = np.zeros_like(Ec)
    dL_ic = np.zeros_like(Ec)
    E_mech_per_Msun = 0.0

    # CCSN / ECSN / BH_fb / PPISN components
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

    # PISN component (binned M_He from SEVN, Heger & Woosley 2002 E_PISN ~ [5 + 1.304*(M_He-64)]*1e51 erg)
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


def main() -> None:
    os.makedirs(RES_DIR, exist_ok=True)
    os.makedirs(FIG_DIR, exist_ok=True)
    vt = sim.load_verner96_table()

    # Load all completed run JSONs (separate G_sn_* fixed SN-only runs from XRB runs)
    files = sorted([f for f in os.listdir(RUNS_DIR) if f.endswith(".json")])
    if not files:
        raise RuntimeError(f"No run JSONs found in {RUNS_DIR}")
    summaries: dict[str, dict] = {}
    sn_overrides: dict[str, dict] = {}
    for fn in files:
        name = fn[:-5]
        with open(os.path.join(RUNS_DIR, fn)) as f:
            raw = json.load(f)
        if name.startswith("G_sn_"):
            sn_overrides[name] = summarize_run(raw, vt)
        else:
            summaries[name] = summarize_run(raw, vt)
    # Apply exact PISN-fixed SN histograms from G_sn_* to the corresponding full IMF runs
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
    print(f"[ANALYZE] Loaded {len(summaries)} XRB runs + {len(sn_overrides)} exact PISN-fixed SN runs from {RUNS_DIR}")

    # Save compact CSV summary table of ALL runs
    csv_path = os.path.join(RES_DIR, "sevn_runs_summary.csv")
    with open(csv_path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow([
            "run", "Z", "imf", "pairing", "f_b", "ce_alpha", "sn_kicks", "sn_mode", "sn_pisn",
            "eddf", "n_bin", "n_xrb", "n_fail_bin", "dm_ratio", "M_total_formed",
            "L05_2_slim_sc", "err_05_2_sc", "L05_2_cap_sc", "L05_2_uncap_sc",
            "L05_2_slim_mcd", "L01_2_slim_sc", "L05_8_slim_sc", "err_05_8_sc",
            "L2_10_slim_sc", "L02_95_slim_sc", "L_bol_slim",
            "sn_NS_CCSN", "sn_BH_fb", "sn_BH_DC", "sn_PPISN", "sn_PISN", "wall_s",
        ])
        for name, s in sorted(summaries.items()):
            c = s["config"]; st = s["stats"]
            dm_r = st["dm_jit_sum"] / st["dm_act_sum"] if st["dm_act_sum"] > 0 else 0.0
            w.writerow([
                name, c["Z"], c["imf"], c["pairing"], c["f_b"], c["ce_alpha"], c["sn_kicks"],
                c["sn_mode"], c["sn_pisn"], c["eddf"], c["n_bin"], st["n_xrb_binaries"],
                st["n_bin_failed"], f"{dm_r:.6f}", f"{s['M_total_formed']:.3e}",
                f"{s['L_05_2_sc']:.4e}", f"{s['err_05_2_sc']:.4e}",
                f"{s['edd_bands']['cap']['L_05_2']:.4e}", f"{s['edd_bands']['uncap']['L_05_2']:.4e}",
                f"{s['L_05_2_mcd']:.4e}", f"{s['L_01_2_sc']:.4e}",
                f"{s['L_05_8_sc']:.4e}", f"{s['err_05_8_sc']:.4e}",
                f"{s['L_2_10_sc']:.4e}", f"{s['edd_bands']['slim']['L_02_95']:.4e}",
                f"{s['L_bol']:.4e}",
                f"{s['sn_rate_per_Msun']['NS_CCSN']:.3e}",
                f"{s['sn_rate_per_Msun']['BH_fb']:.3e}",
                f"{s['sn_rate_per_Msun']['BH_DC']:.3e}",
                f"{s['sn_rate_per_Msun']['PPISN']:.3e}",
                f"{s['sn_rate_per_Msun']['PISN']:.3e}",
                f"{st['wall_s']:.2f}",
            ])

    # 1. Metallicity curve comparison (does low-Z rise continue to Z=0?)
    z_curves = {}
    for prefix in ["A_int1_Z", "A_kroupa_Z", "A_sal_Z", "C_qflat_int1_Z", "F_kroupa_qflat_Z", "F_sal_qflat_Z"]:
        pts = []
        for name, s in summaries.items():
            if name.startswith(prefix) or (prefix == "A_sal_Z" and name == "F_sal_Z1em4"):
                pts.append({
                    "name": name, "Z": s["config"]["Z"],
                    "Z_over_Zsun_002": s["config"]["Z"] / 0.02,
                    "Z_over_Zsun_00142": s["config"]["Z"] / 0.0142,
                    "L_05_2": s["L_05_2_sc"], "err_05_2": s["err_05_2_sc"],
                    "L_05_2_cap": s["edd_bands"]["cap"]["L_05_2"],
                    "L_05_2_uncap": s["edd_bands"]["uncap"]["L_05_2"],
                    "L_05_8": s["L_05_8_sc"], "err_05_8": s["err_05_8_sc"],
                    "L_01_2": s["L_01_2_sc"], "L_2_10": s["L_2_10_sc"],
                    "chan_05_2": s["chan_05_2"],
                })
        pts.sort(key=lambda x: x["Z"])
        if pts:
            z_curves[prefix.rstrip("_")] = pts

    # 2. Pop III IMF comparison vs Gessey-Jones+25 Table 1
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
        emp_name = {"int2": "B_emp_int2", "int1": "A_int1_Z5em4", "int05": "B_emp_int05",
                    "int0": "B_emp_int0", "top": "B_emp_top", "sal": "A_sal_Z5em4"}.get(imf_key)
        emp_05_2 = summaries[emp_name]["L_05_2_sc"] if (emp_name and emp_name in summaries) else None
        gj = GJ25_TABLE1.get(imf_key)
        imf_table.append({
            "imf": imf_key, "run": run_name,
            "L_05_2_slim": s["L_05_2_sc"], "err_05_2": s["err_05_2_sc"],
            "L_05_2_cap": s["edd_bands"]["cap"]["L_05_2"],
            "L_05_2_uncap": s["edd_bands"]["uncap"]["L_05_2"],
            "L_02_95_slim": s["edd_bands"]["slim"]["L_02_95"],
            "L_02_95_cap": s["edd_bands"]["cap"]["L_02_95"],
            "L_02_95_uncap": s["edd_bands"]["uncap"]["L_02_95"],
            "GJ25_02_95": gj,
            "ratio_to_GJ25_slim": (s["edd_bands"]["slim"]["L_02_95"] / gj) if gj else None,
            "L_05_2_emp_5em4": emp_05_2,
            "ratio_Z0_to_0025Zsun": (s["L_05_2_sc"] / emp_05_2) if emp_05_2 else None,
            "chan_05_2": s["chan_05_2"],
            "sn_rate_per_Msun": s["sn_rate_per_Msun"],
            "sn_ep_pisn_erg_per_Msun": s["sn_ep_pisn_erg_per_Msun"],
        })

    # 3. BPS systematic sensitivity (dex shifts relative to A_int1_Z1em11 & A_int1_Z5em4)
    bps_sens = {"popIII": [], "emp_5em4": [], "top_pisn": [], "mist_lt2Msun": []}
    ref_p = summaries.get("A_int1_Z1em11")
    if ref_p:
        for name, s in sorted(summaries.items()):
            if name.startswith("C_popIII_"):
                bps_sens["popIII"].append({
                    "variant": name.replace("C_popIII_", ""),
                    "L_05_2": s["L_05_2_sc"], "err_05_2": s["err_05_2_sc"],
                    "ratio_to_fid": s["L_05_2_sc"] / max(ref_p["L_05_2_sc"], 1e-99),
                    "dex_shift": math.log10(max(s["L_05_2_sc"], 1e-30) / max(ref_p["L_05_2_sc"], 1e-30)),
                })
    ref_e = summaries.get("A_int1_Z5em4")
    if ref_e:
        for name, s in sorted(summaries.items()):
            if name.startswith("C_emp_"):
                bps_sens["emp_5em4"].append({
                    "variant": name.replace("C_emp_", ""),
                    "L_05_2": s["L_05_2_sc"], "err_05_2": s["err_05_2_sc"],
                    "ratio_to_fid": s["L_05_2_sc"] / max(ref_e["L_05_2_sc"], 1e-99),
                    "dex_shift": math.log10(max(s["L_05_2_sc"], 1e-30) / max(ref_e["L_05_2_sc"], 1e-30)),
                })
    ref_t = summaries.get("B_popIII_top")
    if ref_t:
        for name, s in sorted(summaries.items()):
            if name.startswith("C_top_"):
                bps_sens["top_pisn"].append({
                    "variant": name.replace("C_top_", ""),
                    "L_05_2": s["L_05_2_sc"], "sn_PISN": s["sn_rate_per_Msun"]["PISN"],
                    "sn_PPISN": s["sn_rate_per_Msun"]["PPISN"],
                    "ratio_to_fid": s["L_05_2_sc"] / max(ref_t["L_05_2_sc"], 1e-99),
                })
    for name, s in sorted(summaries.items()):
        if name.startswith("D_mist_sal_") and name.endswith("_mt0.98"):
            base2 = name.replace("_mt0.98", "_mt2.0")
            if base2 in summaries:
                s2 = summaries[base2]
                bps_sens["mist_lt2Msun"].append({
                    "Z": s["config"]["Z"],
                    "L_05_2_mt098": s["L_05_2_sc"],
                    "L_05_2_mt20": s2["L_05_2_sc"],
                    "ratio_098_to_20": s["L_05_2_sc"] / max(s2["L_05_2_sc"], 1e-99),
                    "L_05_8_mt098": s["L_05_8_sc"],
                    "L_05_8_mt20": s2["L_05_8_sc"],
                })

    # 4. Convergence tables (MC n_bin & radial grid n_r)
    conv = {"n_bin": [], "n_r": [], "popIII_table_check": {}}
    nbin_runs = sorted([k for k in summaries if k.startswith("E_conv_popIII_n")],
                       key=lambda x: int(x.split("_n")[-1]))
    if nbin_runs:
        ref_val = summaries[nbin_runs[-1]]["L_05_2_sc"]
        for k in nbin_runs:
            s = summaries[k]
            conv["n_bin"].append({
                "n_bin": s["config"]["n_bin"], "L_05_2": s["L_05_2_sc"], "err_05_2": s["err_05_2_sc"],
                "rel_err_jk": s["err_05_2_sc"] / max(s["L_05_2_sc"], 1e-99),
                "rel_diff_finest": (s["L_05_2_sc"] - ref_val) / max(ref_val, 1e-99),
            })
    nr_runs = sorted([k for k in summaries if k.startswith("E_conv_nr")],
                     key=lambda x: int(x.split("_nr")[-1]))
    if nr_runs:
        ref_val = summaries[nr_runs[-1]]["L_05_2_sc"]
        for k in nr_runs:
            s = summaries[k]
            conv["n_r"].append({
                "n_r": s["config"]["n_r"], "L_05_2": s["L_05_2_sc"],
                "rel_diff_finest": (s["L_05_2_sc"] - ref_val) / max(ref_val, 1e-99),
            })
    if "A_check_popIII_table" in summaries and "A_int1_Z1em11" in summaries:
        a = summaries["A_check_popIII_table"]["L_05_2_sc"]
        b = summaries["A_int1_Z1em11"]["L_05_2_sc"]
        conv["popIII_table_check"] = {
            "SEVN_parsec_ov05_AGB_popIII": a,
            "SEVNtracks_parsec_ov05_AGB": b,
            "rel_diff": abs(a - b) / max(b, 1e-99),
        }

    # 5. Unified Pop III HMXB vs SNR-thermal vs IC-CMB comparison & absorption phase diagram
    z_grid = [6.0, 10.0, 15.0, 20.0, 25.0, 30.0]
    nh_grid = np.geomspace(1e19, 1e23, 25)
    n0_grid = [0.01, 0.1, 1.0, 10.0, 100.0]
    epse_grid = [1e-4, 3e-4, 1e-3, 2e-3, 5e-3, 1e-2]
    B_grid = [1e-9, 1e-7, 1e-5, 1e-4, 5e-4]

    channel_comp = {}
    fid_run = summaries.get("A_int1_Z1em11")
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
            "L_hmxb_05_2_slim": s["L_05_2_sc"],
            "L_hmxb_05_2_cap": s["edd_bands"]["cap"]["L_05_2"],
            "L_hmxb_05_2_uncap": s["edd_bands"]["uncap"]["L_05_2"],
            "L_snr_05_2_n1": snic["L_snr_05_2"],
            "L_ic_05_2_epse2e3": snic["L_ic_05_2"],
            "L_snr_05_2_hn": snic_hi["L_snr_05_2"],
            "L_ic_05_2_epse1e2_hn": snic_hi["L_ic_05_2"],
            "L_mech_per_SFR": snic["L_mech_per_SFR"],
            "fX_snr_over_Lmech": snic["L_snr_05_2"] / max(snic["L_mech_per_SFR"], 1e-99),
            "fX_ic_over_Lmech": snic["L_ic_05_2"] / max(snic["L_mech_per_SFR"], 1e-99),
            "winner_intrinsic": max([("HMXB", s["L_05_2_sc"]), ("SNR", snic["L_snr_05_2"]),
                                     ("IC-CMB", snic["L_ic_05_2"])], key=lambda x: x[1])[0],
        })
    channel_comp["imf_at_z20_n1"] = imf_channels

    # Density & beta_e sweep at z=20 for Int-1, Sal, Top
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
                    "L_hmxb_05_2": s["L_05_2_sc"],
                    "L_snr_05_2": res["L_snr_05_2"],
                    "L_snr_01_2": res["L_snr_01_2"],
                    "L_ic_05_2": res["L_ic_05_2"],
                })
    channel_comp["n0_beta_sweep_z20"] = n0_sweep

    # Redshift x N_H dominance phase maps (for Int-1, Sal, and Top) under BOTH equal-N_H and differential geometry!
    # Differential: HMXB compact N_H = N_H, SNR cleared bubble 0.1*N_H, IC-CMB halo/IGM electrons N_H = 0
    phase_maps = {}
    for imf_key, run_name in [("int1", "A_int1_Z1em11"), ("sal", "A_sal_Z1em11"), ("top", "B_popIII_top")]:
        if run_name not in summaries:
            continue
        s = summaries[run_name]
        dL_hmxb = np.array(s["dLdE_slim_sc"])
        win_eq = np.zeros((len(z_grid), len(nh_grid)), dtype=int)   # 0=HMXB, 1=SNR, 2=IC-CMB
        win_diff = np.zeros((len(z_grid), len(nh_grid)), dtype=int)
        win_eq_hi = np.zeros((len(z_grid), len(nh_grid)), dtype=int) # eps_e=1e-2, p=2.0, f_hn=0.3
        spec_z20 = None
        for iz, zv in enumerate(z_grid):
            snic = compute_popiii_snr_ic_for_imf(s, z=zv, n_H=1.0, B_G=1e-6, eps_e=2e-3, p_inj=2.2)
            snic_hi = compute_popiii_snr_ic_for_imf(s, z=zv, n_H=1.0, B_G=1e-6, eps_e=1e-2, p_inj=2.0, f_hn=0.3)
            if zv == 20.0:
                spec_z20 = {
                    "E_cen": Ec.tolist(),
                    "HMXB": dL_hmxb.tolist(),
                    "SNR": snic["dLdE_snr"].tolist(),
                    "IC_CMB": snic["dLdE_ic"].tolist(),
                    "IC_CMB_hi": snic_hi["dLdE_ic"].tolist(),
                }
            for inh, nh in enumerate(nh_grid):
                lh_eq = band_int(Ee, sim.attenuate_spectrum(Ec, dL_hmxb, nh, 0.0, 0.0, vt), 0.5, 2.0)
                ls_eq = band_int(Ee, sim.attenuate_spectrum(Ec, snic["dLdE_snr"], nh, 0.0, 0.0, vt), 0.5, 2.0)
                li_eq = band_int(Ee, sim.attenuate_spectrum(Ec, snic["dLdE_ic"], nh, 0.0, 0.0, vt), 0.5, 2.0)
                win_eq[iz, inh] = int(np.argmax([lh_eq, ls_eq, li_eq]))

                ls_df = band_int(Ee, sim.attenuate_spectrum(Ec, snic["dLdE_snr"], 0.1 * nh, 0.0, 0.0, vt), 0.5, 2.0)
                li_df = band_int(Ee, snic["dLdE_ic"], 0.5, 2.0)
                win_diff[iz, inh] = int(np.argmax([lh_eq, ls_df, li_df]))

                ls_hi = band_int(Ee, sim.attenuate_spectrum(Ec, snic_hi["dLdE_snr"], nh, 0.0, 0.0, vt), 0.5, 2.0)
                li_hi = band_int(Ee, sim.attenuate_spectrum(Ec, snic_hi["dLdE_ic"], nh, 0.0, 0.0, vt), 0.5, 2.0)
                win_eq_hi[iz, inh] = int(np.argmax([lh_eq, ls_hi, li_hi]))
        phase_maps[imf_key] = {
            "z_grid": z_grid, "nh_grid": nh_grid.tolist(),
            "winner_equal_nh": win_eq.tolist(),
            "winner_diff_nh": win_diff.tolist(),
            "winner_equal_nh_optimistic_sn": win_eq_hi.tolist(),
            "spec_z20": spec_z20,
        }
    channel_comp["phase_maps"] = phase_maps

    # (eps_e, B) sweep at z=20 & z=10 for Salpeter (where IC-CMB is most competitive!) and Int-1
    # Note IC-CMB scales linearly with eps_e -> compute once per (z, B) and scale!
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
            "L_hmxb_05_2": s["L_05_2_sc"],
            "L_ic_z20_p2": mat.tolist(),
            "L_ic_z10_p2": mat_z10.tolist(),
        }
    channel_comp["eps_e_B_sweep"] = eb_sweep

    # Escape fraction curve vs N_H at primordial Z=0 (neutral vs ionized) vs Z=0.03 Zsun vs Z=1 Zsun
    esc_table = []
    dL_h0 = np.array(fid_run["dLdE_slim_sc"])
    l_h0_int = band_int(Ee, dL_h0, 0.5, 2.0)
    snic20 = compute_popiii_snr_ic_for_imf(fid_run, z=20.0, n_H=1.0, B_G=1e-6, eps_e=2e-3, p_inj=2.2)
    l_s0_int = band_int(Ee, snic20["dLdE_snr"], 0.5, 2.0)
    l_i0_int = band_int(Ee, snic20["dLdE_ic"], 0.5, 2.0)
    for nh in [1e19, 1e20, 1e21, 3e21, 1e22, 3e22, 1e23]:
        esc_table.append({
            "N_H": nh,
            "fesc_hmxb_Z0": band_int(Ee, sim.attenuate_spectrum(Ec, dL_h0, nh, 0.0, 0.0, vt), 0.5, 2.0) / max(l_h0_int, 1e-99),
            "fesc_hmxb_Z0_ion": band_int(Ee, sim.attenuate_spectrum(Ec, dL_h0, nh, 0.0, 1.0, vt), 0.5, 2.0) / max(l_h0_int, 1e-99),
            "fesc_hmxb_Z003": band_int(Ee, sim.attenuate_spectrum(Ec, dL_h0, nh, 0.03, 0.0, vt), 0.5, 2.0) / max(l_h0_int, 1e-99),
            "fesc_snr_Z0": band_int(Ee, sim.attenuate_spectrum(Ec, snic20["dLdE_snr"], nh, 0.0, 0.0, vt), 0.5, 2.0) / max(l_s0_int, 1e-99),
            "fesc_ic_Z0": band_int(Ee, sim.attenuate_spectrum(Ec, snic20["dLdE_ic"], nh, 0.0, 0.0, vt), 0.5, 2.0) / max(l_i0_int, 1e-99),
        })
    channel_comp["escape_fractions_05_2"] = esc_table

    # Save master JSON results
    master = {
        "z_curves": z_curves,
        "lehmer24_table7_05_8": LEHMER24_TABLE7,
        "imf_table": imf_table,
        "bps_systematics": bps_sens,
        "convergence": conv,
        "channel_comparison": channel_comp,
    }
    with open(os.path.join(RES_DIR, "master_results.json"), "w") as f:
        json.dump(master, f, indent=2)

    # Save SSP & Comptonization breakdown for key runs
    key_details = {}
    for rn in ["A_int1_Z1em11", "A_sal_Z1em11", "B_popIII_top", "A_int1_Z5em4", "A_kroupa_Z5em4", "A_kroupa_Z2em2"]:
        if rn in summaries:
            s = summaries[rn]
            key_details[rn] = {
                "T_cen_Myr": s["T_cen_Myr"],
                "ssp_05_2": s["ssp_05_2"],
                "ssp_05_8": s["ssp_05_8"],
                "sfh_05_2": s["sfh_05_2"],
                "sfh_05_8": s["sfh_05_8"],
                "sc_sens": s["sc_sens"],
                "chan_05_2": s["chan_05_2"],
                "sn_rate_per_Msun": s["sn_rate_per_Msun"],
                "sn_mej_mean_Msun": s["sn_mej_mean_Msun"],
            }
    with open(os.path.join(RES_DIR, "key_sfh_and_chan.json"), "w") as f:
        json.dump(key_details, f, indent=2)

    # -------------------------------------------------------------------------
    # Figures
    # -------------------------------------------------------------------------
    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.25})

    # Fig 1: Metallicity curve + Pop III IMF comparison vs GJ25
    fig, axes = plt.subplots(1, 2, figsize=(12.8, 5.2))
    ax = axes[0]
    styles = [
        ("A_int1_Z", "Int-1 random_imf (0.5–2 keV)", "#1f77b4", "o", "-"),
        ("C_qflat_int1_Z", "Int-1 sana_qflat (0.5–2 keV)", "#ff7f0e", "s", "--"),
        ("F_sal_qflat_Z", "Salpeter sana_qflat (0.5–2 keV)", "#2ca02c", "^", "-"),
        ("A_sal_Z", "Salpeter random_imf (0.5–2 keV)", "#8c564b", "v", ":"),
        ("F_kroupa_qflat_Z", "Kroupa sana_qflat (0.5–8 keV)", "#d62728", "D", "-"),
    ]
    for key, lbl, col, mk, ls in styles:
        if key not in z_curves:
            continue
        pts = z_curves[key]
        zv = np.array([max(p["Z"], 1e-7) / 0.02 for p in pts]) # plot Z=1e-11 at left edge tick
        if "0.5–8" in lbl:
            yv = np.array([p["L_05_8"] for p in pts])
            ye = np.array([p["err_05_8"] for p in pts])
        else:
            yv = np.array([p["L_05_2"] for p in pts])
            ye = np.array([p["err_05_2"] for p in pts])
        mask = yv > 0
        ax.errorbar(zv[mask], yv[mask], yerr=ye[mask], color=col, marker=mk, ls=ls, label=lbl, capsize=2)
    # Lehmer+24 Table 7 (0.5-8 keV)
    lz = np.array([r[0] for r in LEHMER24_TABLE7])
    ly = 10.0 ** np.array([r[1] for r in LEHMER24_TABLE7])
    ly_hi = 10.0 ** np.array([r[1] + r[2] for r in LEHMER24_TABLE7])
    ly_lo = 10.0 ** np.array([r[1] - r[3] for r in LEHMER24_TABLE7])
    ax.fill_between(lz, ly_lo, ly_hi, color="gray", alpha=0.18, label="Lehmer+24 T7 (0.5–8 keV, 68%)")
    ax.plot(lz, ly, color="k", ls=":", lw=1.8)
    ax.axvline(0.03, color="purple", ls="--", lw=1, alpha=0.7)
    ax.text(0.033, 2e39, "0.03 Z$_\\odot$", color="purple", fontsize=8.5, rotation=90)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel(r"$Z / Z_\odot$ ($Z_\odot=0.02$; leftmost point $= Z=10^{-11}$ Pop III)")
    ax.set_ylabel(r"$L_X / \mathrm{SFR}$ [erg s$^{-1}$ (M$_\odot$ yr$^{-1}$)$^{-1}$]")
    ax.set_title("Metallicity Dependence: Low-$Z$ Rise into Pop III")
    ax.set_ylim(1e38, 1e43)
    ax.legend(fontsize=8, loc="lower left")

    ax = axes[1]
    labels = [r["imf"] for r in imf_table]
    x = np.arange(len(labels))
    y_slim = np.array([r["L_05_2_slim"] for r in imf_table])
    y_cap = np.array([r["L_05_2_cap"] for r in imf_table])
    y_unc = np.array([r["L_05_2_uncap"] for r in imf_table])
    y_0295 = np.array([r["L_02_95_slim"] for r in imf_table])
    y_gj = np.array([r["GJ25_02_95"] if r["GJ25_02_95"] else np.nan for r in imf_table])
    ax.bar(x - 0.18, y_slim, width=0.34, color="#1f77b4", label="SEVN 0.5–2 keV (slim)")
    ax.errorbar(x - 0.18, y_slim, yerr=[np.maximum(0, y_slim - y_cap), np.maximum(0, y_unc - y_slim)],
                fmt="none", ecolor="k", capsize=3, lw=1.2, label="cap / uncap bracket")
    ax.bar(x + 0.18, y_0295, width=0.34, color="#6baed6", alpha=0.8, label="SEVN 0.2–95.65 keV (slim)")
    ax.scatter(x + 0.18, y_gj, marker="*", s=110, color="#d62728", zorder=5, label="Gessey-Jones+25 T1 (0.2–95.65)")
    ax.set_yscale("log"); ax.set_xticks(x); ax.set_xticklabels(labels, rotation=20)
    ax.set_ylabel(r"$L_X / \mathrm{SFR}$ [erg s$^{-1}$ (M$_\odot$ yr$^{-1}$)$^{-1}$]")
    ax.set_title(r"Pop III ($Z=10^{-11}$) IMF Comparison vs Gessey-Jones+25")
    ax.set_ylim(1e39, 1e43)
    ax.legend(fontsize=8, loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig1_metallicity_and_imf.png"), dpi=160)
    plt.close(fig)

    # Fig 2: SFH curves + BPS systematic tornado chart
    fig, axes = plt.subplots(1, 2, figsize=(13.2, 5.4))
    ax = axes[0]
    for rn, lbl, col in [
        ("A_int1_Z1em11", "Pop III Int-1 (0.5–2)", "#1f77b4"),
        ("A_sal_Z1em11", "Pop III Sal (0.5–2)", "#2ca02c"),
        ("B_popIII_top", "Pop III Top (0.5–2)", "#9467bd"),
        ("A_int1_Z5em4", "0.025 Z$_\\odot$ Int-1 (0.5–2)", "#ff7f0e"),
        ("A_kroupa_Z2em2", "1 Z$_\\odot$ Kroupa (0.5–8)", "#d62728"),
    ]:
        if rn not in summaries:
            continue
        s = summaries[rn]
        tc = np.array(s["T_cen_Myr"])
        yy = np.array(s["ssp_05_8"] if "0.5–8" in lbl else s["ssp_05_2"])
        m = (yy > 0) & (tc <= 1000.0)
        ax.plot(tc[m], yy[m], marker="o", ms=3.5, color=col, label=lbl)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("SSP age $t$ [Myr]")
    ax.set_ylabel(r"$L_X(t) / M_\star$ [erg s$^{-1}$ M$_\odot^{-1}$]")
    ax.set_title("Instantaneous-Burst Delay-Time Evolution")
    ax.set_ylim(1e30, 1e37)
    ax.legend(fontsize=8)

    ax = axes[1]
    vars_p = sorted(bps_sens["popIII"], key=lambda r: r["dex_shift"])
    if vars_p:
        names = [v["variant"] for v in vars_p]
        dex = [v["dex_shift"] for v in vars_p]
        yy = np.arange(len(names))
        cols = ["#d62728" if d < 0 else "#1f77b4" for d in dex]
        ax.barh(yy, dex, color=cols, alpha=0.85)
        ax.axvline(0.0, color="k", lw=1)
        ax.set_yticks(yy); ax.set_yticklabels(names, fontsize=7.8)
        ax.set_xlabel(r"$\Delta \log_{10}(L_{X,0.5\text{–}2}/\mathrm{SFR})$ vs fiducial Pop III Int-1 [dex]")
        ax.set_title("Pop III BPS Parameter Sensitivity (SEVN v2.17.5)")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig2_sfh_and_bps_systematics.png"), dpi=160)
    plt.close(fig)

    # Fig 3: Pop III spectra & escape fraction vs N_H
    fig, axes = plt.subplots(1, 2, figsize=(12.8, 5.2))
    sp = phase_maps["int1"]["spec_z20"]
    E_c = np.array(sp["E_cen"])
    ax = axes[0]
    ax.plot(E_c, E_c * np.array(sp["HMXB"]), color="#1f77b4", lw=2, label="HMXB (Int-1, slim+SIMPL)")
    ax.plot(E_c, E_c * np.array(sp["SNR"]), color="#ff7f0e", lw=2, label=r"Thermal SNR ($n_0=1$, $z=20$)")
    ax.plot(E_c, E_c * np.array(sp["IC_CMB"]), color="#2ca02c", lw=2, label=r"IC-CMB ($\epsilon_e=2\times10^{-3}, p=2.2$)")
    ax.plot(E_c, E_c * np.array(sp["IC_CMB_hi"]), color="#2ca02c", ls="--", lw=1.6, label=r"IC-CMB ($\epsilon_e=10^{-2}, p=2.0, f_{\rm HN}=0.3$)")
    ax.axvspan(0.5, 2.0, color="gray", alpha=0.14, label="0.5–2 keV band")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(0.05, 50.0); ax.set_ylim(1e35, 1e43)
    ax.set_xlabel("Rest-frame Photon Energy $E$ [keV]")
    ax.set_ylabel(r"$E\,L_E / \mathrm{SFR}$ [erg s$^{-1}$ (M$_\odot$ yr$^{-1}$)$^{-1}$]")
    ax.set_title(r"Pop III Int-1 Intrinsic Spectra at $z=20$")
    ax.legend(fontsize=7.8, loc="lower left")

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

    # Fig 4: Quantitative luminosity ratios & critical Pop III binary fraction f_b,crit
    fig, axes = plt.subplots(1, 3, figsize=(16.5, 4.9))
    nh_arr = np.array(phase_maps["top"]["nh_grid"])
    z_arr = np.array(phase_maps["top"]["z_grid"])

    # Panel 1: log10(L_SNR,esc / L_HMXB,esc) for Top-heavy, differential N_H (0.1*N_H vs N_H), n_H=1
    s_top = summaries["B_popIII_top"]
    dL_h_top = np.array(s_top["dLdE_slim_sc"])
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
    axes[0].set_title(r"Top-heavy: $\log_{10}(L_{\rm SNR,esc}/L_{\rm HMXB,esc})$" "\n" r"($n_0=1$, diff. $0.1N_H$, $f_b=0.28$)", fontsize=9.5)
    fig.colorbar(im1, ax=axes[0], label="dex (0 = parity)", pad=0.03, fraction=0.046)

    # Panel 2: log10(L_IC,esc / L_HMXB,esc) for Salpeter, optimistic SN (eps_e=1e-2, p=2.0, f_HN=0.3), diff. N_H=0
    s_sal = summaries["A_sal_Z1em11"]
    dL_h_sal = np.array(s_sal["dLdE_slim_sc"])
    rat_ic = np.zeros((len(z_arr), len(nh_arr)))
    for iz, zv in enumerate(z_arr):
        snic_hi = compute_popiii_snr_ic_for_imf(s_sal, z=float(zv), n_H=1.0, B_G=1e-6, eps_e=1e-2, p_inj=2.0, f_hn=0.3)
        li0 = band_int(Ee, snic_hi["dLdE_ic"], 0.5, 2.0)
        for inh, nh in enumerate(nh_arr):
            lh = band_int(Ee, sim.attenuate_spectrum(Ec, dL_h_sal, nh, 0.0, 0.0, vt), 0.5, 2.0)
            rat_ic[iz, inh] = math.log10(max(li0, 1e-99) / max(lh, 1e-99))
    im2 = axes[1].pcolormesh(np.log10(nh_arr), z_arr, rat_ic, cmap="coolwarm", vmin=-3.0, vmax=0.0, shading="nearest")
    cs2 = axes[1].contour(np.log10(nh_arr), z_arr, rat_ic, levels=[-2.0, -1.5, -1.0], colors="k", linewidths=0.8)
    axes[1].clabel(cs2, inline=True, fontsize=8, fmt="%.1f")
    axes[1].set_xlabel(r"$\log_{10}(N_H / \mathrm{cm}^{-2})$")
    axes[1].set_ylabel("Redshift $z$")
    axes[1].set_title(r"Salpeter: $\log_{10}(L_{\rm IC,esc}/L_{\rm HMXB,esc})$" "\n" r"($\epsilon_e=10^{-2},p=2.0,f_{\rm HN}=0.3$, diff. $N_H=0$)", fontsize=9.5)
    fig.colorbar(im2, ax=axes[1], label="dex (0 = parity)", pad=0.03, fraction=0.046)

    # Panel 3: Critical binary fraction f_b,crit below which SNR or IC-CMB overtakes HMXB (z=20, diff. N_H=1e22)
    ax3 = axes[2]
    nh_ref = 1e22
    fb_crit_table = []
    for ik, rn, col, ls_s in [("sal", "A_sal_Z1em11", "#2ca02c", "-"),
                              ("int1", "A_int1_Z1em11", "#1f77b4", "-"),
                              ("top", "B_popIII_top", "#9467bd", "-")]:
        s_i = summaries[rn]
        lh_slim_esc = band_int(Ee, sim.attenuate_spectrum(Ec, np.array(s_i["dLdE_slim_sc"]), nh_ref, 0.0, 0.0, vt), 0.5, 2.0)
        lh_cap_esc = band_int(Ee, sim.attenuate_spectrum(Ec, np.array(s_i["dLdE_cap_sc"]), nh_ref, 0.0, 0.0, vt), 0.5, 2.0)
        fb_slim = []
        fb_cap = []
        fb_ic_hi = []
        for n0 in n0_grid:
            res = compute_popiii_snr_ic_for_imf(s_i, z=20.0, n_H=n0, B_G=1e-6, eps_e=2e-3, p_inj=2.2)
            res_hi = compute_popiii_snr_ic_for_imf(s_i, z=20.0, n_H=n0, B_G=1e-6, eps_e=1e-2, p_inj=2.0, f_hn=0.3)
            ls_esc = band_int(Ee, sim.attenuate_spectrum(Ec, res["dLdE_snr"], 0.1 * nh_ref, 0.0, 0.0, vt), 0.5, 2.0)
            li_hi = band_int(Ee, res_hi["dLdE_ic"], 0.5, 2.0)
            c_sl = 0.28 * ls_esc / max(lh_slim_esc, 1e-99)
            c_cp = 0.28 * ls_esc / max(lh_cap_esc, 1e-99)
            c_ic = 0.28 * li_hi / max(lh_slim_esc, 1e-99)
            fb_slim.append(c_sl)
            fb_cap.append(c_cp)
            fb_ic_hi.append(c_ic)
            fb_crit_table.append({"imf": ik, "n_H": n0, "fb_crit_snr_slim": c_sl, "fb_crit_snr_cap": c_cp, "fb_crit_ic_hi_slim": c_ic})
        ax3.plot(n0_grid, fb_slim, marker="o", color=col, ls="-", label=f"{ik} SNR vs slim")
        if ik == "top":
            ax3.plot(n0_grid, fb_cap, marker="s", color=col, ls="--", alpha=0.8, label=f"{ik} SNR vs cap")
        if ik == "sal":
            ax3.plot(n0_grid, [fb_ic_hi[0]] * len(n0_grid), color=col, ls=":", lw=1.6, label=f"sal IC_hi vs slim")
    ax3.axhline(0.28, color="k", ls="-.", lw=1.0, label="fiducial $f_b=0.28$")
    ax3.set_xscale("log"); ax3.set_yscale("log")
    ax3.set_ylim(1e-4, 0.6)
    ax3.set_xlabel(r"Ambient Density $n_H$ [cm$^{-3}$]")
    ax3.set_ylabel(r"Parity Binary Fraction $f_{b,\mathrm{crit}}$")
    ax3.set_title(r"HMXB-SN Parity Threshold ($z=20$, diff. $N_H=10^{22}$)", fontsize=9.5)
    ax3.legend(fontsize=7.2, loc="lower right")
    fig.subplots_adjust(left=0.055, right=0.985, bottom=0.14, top=0.80, wspace=0.45)
    fig.suptitle("Pop III 0.5–2 keV Channel Ratios & Required Binary Fraction (PISN-included SEVN)", y=0.96, fontsize=12)
    fig.savefig(os.path.join(FIG_DIR, "fig4_channel_dominance_phase.png"), dpi=160, bbox_inches="tight")
    plt.close(fig)
    channel_comp["fb_crit_z20_nh1e22_diff"] = fb_crit_table
    with open(os.path.join(RES_DIR, "master_results.json"), "w") as f:
        json.dump(master, f, indent=2)

    print(f"[OK] Wrote {csv_path}, master_results.json, key_sfh_and_chan.json, and 4 figures.")
    print("=== QUICK KEY SUMMARY ===")
    for r in imf_table:
        gj = f"{r['GJ25_02_95']:.2e}" if r["GJ25_02_95"] else "n/a"
        print(f"  IMF {r['imf']:8s}: L05_2(Z0)={r['L_05_2_slim']:.3e} (cap {r['L_05_2_cap']:.2e}, uncap {r['L_05_2_uncap']:.2e}) "
              f"| 0.2-95={r['L_02_95_slim']:.3e} vs GJ25={gj} | Z0/0.025Zsun={r['ratio_Z0_to_0025Zsun']}")


if __name__ == "__main__":
    main()
