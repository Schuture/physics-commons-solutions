#!/usr/bin/env python3
"""
psp_postprocess_and_convergence.py — Complete post-processing of the 90-hour multi-regime
PSP dataset (`intervals_w224.csv` and `pvi_events_w224.csv`) and Hybrid-PIC suite:
  1. Exact Parseval band-calibrated Q_SH check & sensitivity (raw 1/sqrt(35) vs Parseval-calibrated
     band-limited dB_rms vs Chandran 2010 sqrt(2)*dB_band vs Johnston 2025 constants).
  2. Wave-state stratification within EVERY wind regime (R1 Sub-A High-SC, R2 Sup-A High-SC,
     R3 Low-SC) using BOTH strictly-LH circular polarization (max_lh70_ratio >= 0.55 vs < 0.35,
     plus stricter sigma_B > +0.9 diagnostics) AND unsigned Bowen-2024 max_cp_ratio, separating
     broadband ion-scale power jump (Ptot_coloc) from strictly-LH power (PLH_coloc) and
     fractional circular polarization (fLH_coloc = P_LH / P_tot).
  3. Per-block signed helicity audit (H_asym_raw in unflipped +B0 frame), gap-free boxcar-averaged
     ensemble-MEAN signed LET vs |LET|, and explicit sample-coverage counts (N_valid_Qin, N_alpha_valid).
  4. Window-length convergence test (56 s vs 224 s vs 448 s) on 3 representative blocks spanning R1, R2, R3.
  5. Detailed Hybrid-PIC signed 1D folded and unfolded lab-frame FPC profiles C_perp(v_par),
     C_par(v_par) inside vs outside PVI>3 at 128^2 and 256^2, plus convergence table including
     net_to_rms_PiD, f_pvi3_late, closure_err_rel, and signed folded predicted-band FPC shares.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 psp_postprocess_and_convergence.py
"""

import json
import os
import sys
import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
try:
    import psp_conditional_budget as pcb
except ImportError:
    pcb = None


def block_boot(vals, bids, stat="median", n_boot=600, seed=42):
    vals = np.asarray(vals, dtype=np.float64)
    bids = np.asarray(bids)
    m = np.isfinite(vals)
    vals, bids = vals[m], bids[m]
    if len(vals) < 6:
        return [np.nan, np.nan, np.nan]
    fn = np.median if stat == "median" else np.mean
    ub = np.unique(bids)
    if len(ub) < 3:
        return [float(fn(vals)), np.nan, np.nan]
    groups = [vals[bids == b] for b in ub]
    rng = np.random.default_rng(seed)
    nb = len(groups)
    bs = np.empty(n_boot)
    for i in range(n_boot):
        pick = rng.integers(0, nb, size=nb)
        bs[i] = fn(np.concatenate([groups[k] for k in pick]))
    lo, hi = np.percentile(bs, [2.5, 97.5])
    return [float(fn(vals)), float(lo), float(hi)]


def block_boot_pooled_ratio(num, den, bids, n_boot=600, seed=42):
    num = np.asarray(num, dtype=np.float64)
    den = np.asarray(den, dtype=np.float64)
    bids = np.asarray(bids)
    m = np.isfinite(num) & np.isfinite(den)
    num, den, bids = num[m], den[m], bids[m]
    if len(num) < 6 or np.sum(den) <= 0:
        return [np.nan, np.nan, np.nan]
    pt = float(np.sum(num) / (np.sum(den) + 1e-40))
    ub = np.unique(bids)
    if len(ub) < 3:
        return [pt, np.nan, np.nan]
    g_num = np.array([num[bids == b].sum() for b in ub])
    g_den = np.array([den[bids == b].sum() for b in ub])
    rng = np.random.default_rng(seed)
    nb = len(ub)
    bs = np.empty(n_boot)
    for i in range(n_boot):
        pick = rng.integers(0, nb, size=nb)
        bs[i] = g_num[pick].sum() / (g_den[pick].sum() + 1e-40)
    lo, hi = np.percentile(bs, [2.5, 97.5])
    return [pt, float(lo), float(hi)]


def run_parseval_calibration(data_dir):
    """Compare raw 1/sqrt(35) vs exact Parseval-calibrated 5-pt increment Q_SH on 3 representative blocks."""
    import cdflib
    rep = [
        ("R1_2021042806", "20210428", "psp_fld_l2_mag_rtn_2021042806_v02.cdf"),
        ("R2_2020092712", "20200927", "psp_fld_l2_mag_rtn_2020092712_v02.cdf"),
        ("R3_2021081018", "20210810", "psp_fld_l2_mag_rtn_2021081018_v02.cdf"),
    ]
    out = {}
    for label, day, mfn in rep:
        pp = os.path.join(data_dir, f"psp_swp_spi_sf00_l3_mom_{day}_v04.cdf")
        pa = os.path.join(data_dir, f"psp_swp_spi_sf0a_l3_mom_{day}_v04.cdf")
        spi = pcb.load_spi_day(pp, pa if os.path.exists(pa) else None)
        mf = os.path.join(data_dir, mfn)
        # Window convergence: 56s, 224s, 448s
        wconv = {}
        for ws in [56.0, 224.0, 448.0]:
            rows, _, _ = pcb.process_block(mf, spi, win_sec=ws, do_sensitivity=False)
            dfw = pd.DataFrame(rows)
            if len(dfw) < 5:
                continue
            m_fk = dfw["f_icw_lh70"].notna() & dfw["kurt_sub"].notna()
            r_lh = stats.spearmanr(dfw.loc[m_fk, "f_icw_lh70"], dfw.loc[m_fk, "kurt_sub"])[0] if m_fk.sum() > 10 else np.nan
            m_fa = dfw["f_icw"].notna() & dfw["kurt_sub"].notna()
            r_any = stats.spearmanr(dfw.loc[m_fa, "f_icw"], dfw.loc[m_fa, "kurt_sub"])[0] if m_fa.sum() > 10 else np.nan
            wconv[f"w{int(ws)}s"] = {
                "N": int(len(dfw)),
                "med_fQ_tr3": float(dfw["fQ_sh_tr3"].median()),
                "med_fV_tr3": float(dfw["f_pvi3_tr"].median()),
                "med_Qsh_enh": float(dfw["Q_sh_enh"].median()),
                "med_Ptot_coloc_tr": float(dfw["Ptot_coloc_tr"].median()),
                "med_PLH_coloc_tr": float(dfw["PLH_coloc_tr"].median()),
                "med_fLH_coloc_tr": float(dfw["fLH_coloc_tr"].median()),
                "med_kurt_sub": float(dfw["kurt_sub"].median()),
                "rho_lh70_kurt": float(r_lh),
                "rho_ficw_kurt": float(r_any),
            }
        # Exact Parseval-calibrated Q_SH (dividing 5-pt stencil by Parseval factor 2.15 -> band-RMS,
        # and by 2.15/sqrt(2) = 1.52 -> Chandran 2010 sqrt(2)*band-RMS) on 12 windows of this block!
        cm = cdflib.CDF(mf)
        ep_m = cm.varget("epoch_mag_RTN").astype(np.int64) * 1e-9
        B_m  = cm.varget("psp_fld_l2_mag_RTN").astype(np.float64)
        dt_m = float(np.median(np.diff(ep_m[:10000])))
        n_win = int(round(224.0 / dt_m))
        q_raw, q_c10, q_band = [], [], []
        fq_raw, fq_c10, fq_band = [], [], []
        enh_raw, enh_c10, enh_band = [], [], []
        for iw in range(0, min(len(ep_m)//n_win, 48), 4):
            i0, i1 = iw*n_win, (iw+1)*n_win
            Bw = B_m[i0:i1]; tw0, tw1 = ep_m[i0], ep_m[i1-1]
            ms = (spi["t"] >= tw0) & (spi["t"] < tw1) & spi["good"]
            if np.sum(ms) < 20:
                continue
            B0 = float(np.linalg.norm(np.mean(Bw, axis=0)))
            n_m3 = float(np.median(spi["dens"][ms])) * 1e6
            Tperp = float(np.median(spi["Tperp"][ms]))
            V_rtn = np.median(spi["vel_rtn"][ms], axis=0) * 1e3
            Vsw = float(np.linalg.norm(V_rtn))
            vA = (B0*1e-9) / np.sqrt(pcb.MU0 * n_m3 * pcb.MP)
            th = float(np.arccos(np.clip(abs(np.dot(np.mean(Bw, axis=0)/B0, V_rtn)/Vsw), 0, 1)))
            f_di = Vsw / (2*np.pi*(vA / (pcb.QP*B0*1e-9/pcb.MP)))
            L_tr = max(2, min(n_win//20, int(round(1.0/(2.0*max(f_di, 0.5)*dt_m)))))
            dB_tr = np.linalg.norm(Bw[L_tr:] - Bw[:-L_tr], axis=1)
            pvi_tr = np.zeros(n_win); pvi_tr[:-L_tr] = dB_tr / (np.sqrt(np.mean(dB_tr**2)) + 1e-12)
            pad = 2048
            mt = pvi_tr[pad:-pad] > 3.0
            Bmean = np.mean(Bw, axis=0, keepdims=True)
            for fac, ql, fql, enl in [(1.0, q_raw, fq_raw, enh_raw),
                                      (1.52, q_c10, fq_c10, enh_c10),
                                      (2.15, q_band, fq_band, enh_band)]:
                # Rescale fluctuations (Bw - mean(Bw)) by 1/fac while holding background B0 fixed
                B_scaled = Bmean + (Bw - Bmean) / fac
                qt, qrms, _, _ = pcb.compute_5pt_sh_series(B_scaled, dt_m, B0, n_m3, Tperp, Vsw, vA, th)
                qi = qt[pad:-pad]
                qm = float(np.mean(qi))
                ql.append(qm)
                enl.append(qm / (qrms + 1e-30))
                fql.append(float(np.sum(qi[mt]) / (np.sum(qi) + 1e-40)))
        out[label] = {
            "window_convergence": wconv,
            "parseval_Qsh": {
                "raw_sqrt35_med": float(np.median(q_raw)), "raw_fQ3_med": float(np.median(fq_raw)), "raw_enh_med": float(np.median(enh_raw)),
                "C10_div1.52_med": float(np.median(q_c10)), "C10_fQ3_med": float(np.median(fq_c10)), "C10_enh_med": float(np.median(enh_c10)),
                "band_div2.15_med": float(np.median(q_band)), "band_fQ3_med": float(np.median(fq_band)), "band_enh_med": float(np.median(enh_band)),
            }
        }
    return out


def compute_signed_fpc_profiles(sim_dir, h_df):
    """Extract lab-frame signed 1D folded C(|v_par|) and unfolded C(v_par) FPC profiles inside vs outside PVI>3."""
    target_runs = [
        "ctrl_b0.3", "icw_dB0.15_b0.3", "icw_dB0.30_b0.3", "icw_dB0.45_b0.3",
        "kaw_dB0.15_b0.3", "kaw_dB0.30_b0.3", "kaw_dB0.45_b0.3",
        "kaw_Ematched_b0.3", "nosheet_kaw_dB0.30_b0.3",
        "conv_icw_grid256", "conv_kaw_grid256",
        "icw_dB0.30_b0.1", "kaw_dB0.30_b0.1", "icw_dB0.30_b1.0", "kaw_dB0.30_b1.0",
    ]
    bins_v = [(0.0, 0.5), (0.5, 1.0), (1.0, 1.5), (1.5, 2.0), (2.0, 3.0)]
    bins_signed = [(-2.0, -1.5), (-1.5, -1.0), (-1.0, -0.5), (-0.5, 0.0),
                   (0.0, 0.5), (0.5, 1.0), (1.0, 1.5), (1.5, 2.0)]
    profiles = {}
    for name in target_runs:
        sub = h_df[h_df["name"] == name]
        if len(sub) == 0:
            continue
        row = sub.iloc[0]
        fpc_csv = os.path.join(sim_dir, f"{name}_fpc.csv")
        rec = {
            "vol_in": float(row["FPC_vol_in"]),
            "Pperp_in": float(row["FPC_perp_in"]),
            "Pperp_out": float(row["FPC_perp_out"]),
            "Ppar_in": float(row["FPC_par_in"]),
            "Ppar_out": float(row["FPC_par_out"]),
            "Pperp_dens_in": float(row["FPC_perp_dens_in"]),
            "Pperp_dens_out": float(row["FPC_perp_dens_out"]),
            "Ppar_dens_in": float(row["FPC_par_dens_in"]),
            "Ppar_dens_out": float(row["FPC_par_dens_out"]),
            "vres_theory": float(row["vres_theory"]),
            "dS_maxw": float(row["dS_maxw"]),
            "net_to_rms_PiD": float(row["net_to_rms_PiD"]),
            "net_to_rms_ptheta": float(row["net_to_rms_ptheta"]),
            "closure_err_rel": float(row["closure_err_rel"]),
        }
        if os.path.exists(fpc_csv):
            ff = pd.read_csv(fpc_csv)
            vp = ff["vpar"].values
            avp = np.abs(vp)
            vth = np.sqrt(float(row["beta_i"]))
            vres = float(row["vres_theory"])
            band_res = np.abs(avp - vres) <= 0.6 * vth
            band_neg_res = np.abs(vp + vres) <= 0.6 * vth
            band_pos_res = np.abs(vp - vres) <= 0.6 * vth
            for tag, cp_col, ca_col, f_col in [("in", "Cperp_in", "Cpar_in", "f_in"),
                                               ("out", "Cperp_out", "Cpar_out", "f_out")]:
                cp = ff[cp_col].values
                ca = ff[ca_col].values
                ft = float(np.sum(ff[f_col].values)) + 1e-30
                tot_cp = float(np.sum(cp))
                tot_ca = float(np.sum(ca))
                prof_cp = {}
                prof_ca = {}
                for v0, v1 in bins_v:
                    m = (avp >= v0) & (avp < v1)
                    lbl = f"{v0:.1f}_{v1:.1f}"
                    s_cp = float(np.sum(cp[m]))
                    s_ca = float(np.sum(ca[m]))
                    prof_cp[lbl] = {"dens": s_cp / ft, "signed_share": s_cp / tot_cp if abs(tot_cp) > 1e-12 else np.nan}
                    prof_ca[lbl] = {"dens": s_ca / ft, "signed_share": s_ca / tot_ca if abs(tot_ca) > 1e-12 else np.nan}
                prof_cp_signed = {}
                for v0, v1 in bins_signed:
                    m = (vp >= v0) & (vp < v1)
                    lbl = f"{v0:+.1f}_{v1:+.1f}"
                    s_cp = float(np.sum(cp[m]))
                    prof_cp_signed[lbl] = {"dens": s_cp / ft, "signed_share": s_cp / tot_cp if abs(tot_cp) > 1e-12 else np.nan}
                rec[f"Cperp_profile_{tag}"] = prof_cp
                rec[f"Cpar_profile_{tag}"]  = prof_ca
                rec[f"Cperp_unfolded_{tag}"] = prof_cp_signed
                s_res_cp = float(np.sum(cp[band_res]))
                s_res_ca = float(np.sum(ca[band_res]))
                s_neg_cp = float(np.sum(cp[band_neg_res]))
                s_pos_cp = float(np.sum(cp[band_pos_res]))
                rec[f"res_band_Cperp_signed_share_{tag}"] = s_res_cp / tot_cp if abs(tot_cp) > 1e-12 else np.nan
                rec[f"res_band_Cpar_signed_share_{tag}"]  = s_res_ca / tot_ca if abs(tot_ca) > 1e-12 else np.nan
                rec[f"res_band_Cperp_dens_{tag}"] = s_res_cp / ft
                rec[f"res_band_Cpar_dens_{tag}"]  = s_res_ca / ft
                rec[f"neg_vres_Cperp_signed_share_{tag}"] = s_neg_cp / tot_cp if abs(tot_cp) > 1e-12 else np.nan
                rec[f"pos_vres_Cperp_signed_share_{tag}"] = s_pos_cp / tot_cp if abs(tot_cp) > 1e-12 else np.nan
                rec[f"neg_vres_Cperp_dens_{tag}"] = s_neg_cp / ft
                rec[f"pos_vres_Cperp_dens_{tag}"] = s_pos_cp / ft
        profiles[name] = rec
    return profiles


def main():
    import argparse
    script_dir = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser()
    ap.add_argument("--hybrid_only", action="store_true",
                    help="Update only Hybrid-PIC sections of postprocessed_summary.json from sim_dir and hybrid_csv")
    ap.add_argument("--res_dir", default=os.path.join(script_dir, "psp_results"))
    ap.add_argument("--hybrid_csv", default=os.path.join(script_dir, "hybrid_results", "hybrid_suite_summary.csv"))
    ap.add_argument("--sim_dir", default=".tmp/sim_new")
    ap.add_argument("--psp_data_dir", default=".tmp/PC-003159/psp_data")
    args = ap.parse_args()

    res_dir = args.res_dir
    json_path = os.path.join(res_dir, "postprocessed_summary.json")
    existing_out = {}
    if os.path.exists(json_path):
        with open(json_path) as f:
            existing_out = json.load(f)

    def _rename_profile_keys(prof_map):
        cleaned = {}
        for k, v in prof_map.items():
            d = dict(v)
            if "irrev_PiD" in d:
                d["net_to_rms_PiD"] = d.pop("irrev_PiD")
            if "irrev_ptheta" in d:
                d["net_to_rms_ptheta"] = d.pop("irrev_ptheta")
            cleaned[k] = d
        return cleaned

    def _merge_profiles(existing_map, fresh_map):
        merged = _rename_profile_keys(existing_map)
        for k, v in fresh_map.items():
            if "Cperp_profile_in" in v or k not in merged:
                merged[k] = v
            else:
                # Preserve existing 1D profiles while refreshing summary scalars from hybrid_suite_summary.csv
                merged[k].update(v)
        return merged

    if args.hybrid_only:
        out = dict(existing_out)
        h_df = pd.read_csv(args.hybrid_csv)
        new_profiles = compute_signed_fpc_profiles(args.sim_dir, h_df)
        out["hybrid_fpc_signed_profiles"] = _merge_profiles(
            out.get("hybrid_fpc_signed_profiles", {}), new_profiles
        )
        cv = h_df[(h_df["group"] == "conv") | (h_df["name"].isin(["icw_dB0.30_b0.3", "kaw_dB0.30_b0.3"]))]
        conv_cols = ["name", "nx", "ppc", "dt", "eta4", "rel_dEtot", "closure_err_rel", "w_ratio",
                     "f_pvi3_late", "dEth_i", "int_PiD_all", "net_to_rms_PiD", "net_to_rms_ptheta",
                     "frac_PiD_in", "conc_PiD_in", "dln_mu_in", "dln_mu_out", "dS_maxw",
                     "FPC_perp_res_signed_frac_in", "FPC_perp_res_signed_frac_out"]
        out["hybrid_convergence_table"] = cv[conv_cols].to_dict(orient="records")
        with open(json_path, "w") as f:
            json.dump(out, f, indent=2)
        print("Updated Hybrid-PIC sections of", json_path)
        return

    dfi = pd.read_csv(os.path.join(res_dir, "intervals_w224.csv"))
    dfe = pd.read_csv(os.path.join(res_dir, "pvi_events_w224.csv"))

    # Per-block signed helicity audit (in unflipped +B0 frame!)
    blk_hel = {}
    print("================ 0. PER-BLOCK SIGNED HELICITY AUDIT (+B0 FRAME) ================")
    for blk, grp in dfi.groupby("block"):
        rec = {
            "N": int(len(grp)),
            "dom_regime": int(grp["regime"].mode().iloc[0]),
            "med_H_asym_raw": float(grp["H_asym_raw"].median()),
            "med_f_icw_lh70": float(grp["f_icw_lh70"].median()),
            "med_f_icw_lh90": float(grp["f_icw_lh90"].median()),
            "med_f_icw_rh70": float(grp["f_icw_rh70"].median()),
            "med_f_icw_any":  float(grp["f_icw"].median()),
            "med_Ptot_coloc_tr": float(grp["Ptot_coloc_tr"].median()),
            "med_PLH_coloc_tr":  float(grp["PLH_coloc_tr"].median()),
            "med_fLH_coloc_tr":  float(grp["fLH_coloc_tr"].median()),
        }
        blk_hel[str(blk)] = rec
        print(f"  {blk} (R{rec['dom_regime']}, N={rec['N']:3d}): H_raw={rec['med_H_asym_raw']:+.3f} "
              f"| LH70={rec['med_f_icw_lh70']:.3f} RH70={rec['med_f_icw_rh70']:.3f} LH90={rec['med_f_icw_lh90']:.3f} "
              f"| coloc Ptot={rec['med_Ptot_coloc_tr']:.2f}x PLH={rec['med_PLH_coloc_tr']:.2f}x fLH={rec['med_fLH_coloc_tr']:.2f}x")

    # Join block10m median wave metrics onto PVI events for wave-state stratification
    b_map = dfi.groupby("block10m").agg(
        max_cp_10m=("max_cp_ratio", "median"),
        max_lh70_10m=("max_lh70_ratio", "median"),
        max_lh90_10m=("max_lh90_ratio", "median"),
        ficw_lh70_10m=("f_icw_lh70", "median"),
        Cpar_10m=("C_par_sub", "median"),
        theta_10m=("theta_VB_deg", "median"),
    ).reset_index()
    dfe = dfe.merge(b_map, on="block10m", how="left")

    reg_names = {1: "R1_SubA_HighSC", 2: "R2_SupA_HighSC", 3: "R3_LowSC"}
    out = {"per_block_helicity_audit": blk_hel}

    print("\n================ 1. JOINT REGIME x STRICTLY-LH WAVE-STATE CONDITIONAL BUDGET ================")
    tbl_budget = {}
    for rid, rname in reg_names.items():
        sr = dfi[dfi["regime"] == rid]
        for wname, wmask in [
            ("LH_Rich(maxLH70>=0.55)",  sr["max_lh70_ratio"] >= 0.55),
            ("LH_Quiet(maxLH70<0.35)",  sr["max_lh70_ratio"] <  0.35),
            ("CP_Rich(maxCP>=0.55)",    sr["max_cp_ratio"]   >= 0.55),
            ("CP_Quiet(maxCP<0.35)",    sr["max_cp_ratio"]   <  0.35),
            ("All",                     np.ones(len(sr), dtype=bool)),
        ]:
            s = sr[wmask]
            if len(s) < 10:
                continue
            bids = s["block10m"].values
            rec = {
                "N": int(len(s)),
                "N_valid_Qin": int(s["Q_icw_in_pvi"].notna().sum()),
                "N_valid_Qout": int(s["Q_icw_out_pvi"].notna().sum()),
                "N_valid_LET": int((np.isfinite(s["eps_let_s"]) & np.isfinite(s["eps_let_a"])).sum()),
            }
            for col in ["f_icw", "f_icw_lh70", "f_icw_lh90", "f_icw_rh70", "H_asym_raw",
                        "max_cp_ratio", "max_lh70_ratio", "max_lh90_ratio",
                        "C_par_sub", "C_par_kaw_th", "kurt_sub", "gamma_zeta",
                        "f_pvi3_sub", "f_pvi3_tr", "f_pvi4_tr", "f_pvi6_tr", "f_pvi3_in",
                        "Q_sh", "Q_sh_enh", "fQ_sh_tr2", "fQ_sh_tr3", "fQ_sh_tr4", "fQ_sh_tr6",
                        "fQ_sh_in3", "Q_icw_bulk", "Q_icw_bulk_90", "Q_icw_in_pvi", "Q_icw_out_pvi",
                        "Ptot_coloc_tr", "PLH_coloc_tr", "PLH90_coloc_tr", "fLH_coloc_tr",
                        "Ptot_coloc_in", "PLH_coloc_in", "fLH_coloc_in", "eps_let_a"]:
                rec[col] = block_boot(s[col].values, bids, "median", n_boot=500)
            # Absolute modeled Q_SH inside/outside PVI>3 and Q_SH-weighted pooled regime shares
            q_tot = s["Q_sh"].values
            q_in3 = q_tot * s["fQ_sh_tr3"].values
            q_out3 = q_tot * (1.0 - s["fQ_sh_tr3"].values)
            rec["Q_sh_in3"]        = block_boot(q_in3, bids, "median", n_boot=500)
            rec["Q_sh_out3"]       = block_boot(q_out3, bids, "median", n_boot=500)
            rec["Q_sh_mean"]       = block_boot(q_tot, bids, "mean", n_boot=500)
            rec["Q_sh_in3_mean"]   = block_boot(q_in3, bids, "mean", n_boot=500)
            rec["Q_sh_out3_mean"]  = block_boot(q_out3, bids, "mean", n_boot=500)
            rec["pooled_fQ_sh_tr3"] = block_boot_pooled_ratio(q_in3, q_tot, bids, n_boot=500)
            rec["pooled_f_pvi3_tr"] = block_boot(s["f_pvi3_tr"].values, bids, "mean", n_boot=500)
            rec["pooled_conc_tr3"]  = float(rec["pooled_fQ_sh_tr3"][0] / (rec["pooled_f_pvi3_tr"][0] + 1e-12))
            # Signed LET MUST use ensemble MEAN (exact Politano-Pouquet third-order average!)
            rec["eps_let_s_mean"]    = block_boot(s["eps_let_s"].values, bids, "mean", n_boot=500)
            rec["eps_let_a_mean"]    = block_boot(s["eps_let_a"].values, bids, "mean", n_boot=500)
            rec["eps_let_in_s_mean"] = block_boot(s["eps_let_in_s"].values, bids, "mean", n_boot=500)
            rec["eps_let_in_a_mean"] = block_boot(s["eps_let_in_a"].values, bids, "mean", n_boot=500)
            m_l = np.isfinite(s["eps_let_s"]) & np.isfinite(s["eps_let_a"])
            rec["eta_fwd_all"]  = float(s.loc[m_l, "eps_let_s"].mean()    / (s.loc[m_l, "eps_let_a"].mean() + 1e-40)) if m_l.sum() > 0 else np.nan
            rec["eta_fwd_in"]   = float(s.loc[m_l, "eps_let_in_s"].mean() / (s.loc[m_l, "eps_let_in_a"].mean() + 1e-40)) if m_l.sum() > 0 else np.nan
            rec["f_let_abs_in"] = float(s.loc[m_l, "eps_let_in_a"].mean() / (s.loc[m_l, "eps_let_a"].mean() + 1e-40)) if m_l.sum() > 0 else np.nan
            # Resonant strictly-LH Q_ICW sign fractions (damping >0 vs emission <0)
            qi_b = s["Q_icw_bulk"].dropna(); qi_90 = s["Q_icw_bulk_90"].dropna()
            qi_i = s["Q_icw_in_pvi"].dropna(); qi_o = s["Q_icw_out_pvi"].dropna()
            rec["frac_Qicw_bulk_pos"]   = float(np.mean(qi_b > 0))  if len(qi_b) > 0 else np.nan
            rec["frac_Qicw_bulk90_pos"] = float(np.mean(qi_90 > 0)) if len(qi_90) > 0 else np.nan
            rec["frac_Qicw_in_pos"]     = float(np.mean(qi_i > 0))  if len(qi_i) > 0 else np.nan
            rec["frac_Qicw_out_pos"]    = float(np.mean(qi_o > 0))  if len(qi_o) > 0 else np.nan
            mp = s["Q_icw_in_pvi"].notna() & s["Q_icw_out_pvi"].notna() & (s["Q_icw_out_pvi"].abs() > 1e-20)
            rec["N_paired_Qicw"] = int(mp.sum())
            rec["Qicw_in_over_out_abs"] = block_boot((s.loc[mp, "Q_icw_in_pvi"].abs() / s.loc[mp, "Q_icw_out_pvi"].abs()).values,
                                                      s.loc[mp, "block10m"].values, "median", n_boot=500)
            key = f"{rname}__{wname}"
            tbl_budget[key] = rec
            if wname in ("LH_Rich(maxLH70>=0.55)", "LH_Quiet(maxLH70<0.35)", "All"):
                print(f"  {key:40s} N={len(s):3d} (Qin={rec['N_valid_Qin']:3d}) | kurt={rec['kurt_sub'][0]:5.2f} "
                      f"| fQ3={100*rec['fQ_sh_tr3'][0]:4.1f}% | Ptot={rec['Ptot_coloc_tr'][0]:.2f}x PLH={rec['PLH_coloc_tr'][0]:.2f}x fLH={rec['fLH_coloc_tr'][0]:.2f}x "
                      f"| LET_s={rec['eps_let_s_mean'][0]:+.2e} (eta={rec['eta_fwd_all']:+.3f}, in={rec['eta_fwd_in']:+.3f})")
    out["conditional_budget_wave_stratified"] = tbl_budget

    print("\n================ 2. NON-ADIABATIC CGL & ENTROPY EPOCH (REGIME x WAVE / TYPE) ================")
    tbl_ep = {}
    for rid, rname in reg_names.items():
        se = dfe[dfe["regime"] == rid]
        for wname, wmask in [
            ("LH_Rich(maxLH70>=0.55)",  se["max_lh70_10m"] >= 0.55),
            ("LH_Quiet(maxLH70<0.35)",  se["max_lh70_10m"] <  0.35),
            ("All",                     np.ones(len(se), dtype=bool)),
            ("Rotational(comp<0.25)",   se["comp"] < 0.25),
            ("Compressive(comp>=0.25)", se["comp"] >= 0.25),
        ]:
            s = se[wmask]
            if len(s) < 12:
                continue
            bids = s["block10m"].values
            rec = {
                "N_ev": int(len(s)),
                "N_alpha_valid": int(s["dln_mu_a"].notna().sum()),
            }
            for col in ["dln_T", "dln_Tperp", "dln_Tpar", "dln_n", "dln_B",
                        "dln_mu_p", "dln_Jpar_p", "ds_p", "dln_Tperp_a", "dln_mu_a", "ds_a", "dln_TaTp",
                        "Ptot_ratio", "PLH_ratio", "PLH90_ratio", "fLH_ratio"]:
                rec[col] = block_boot(s[col].values, bids, "median", n_boot=500)
            # Audit per-sample identity residual: dln_mu_p - (dln_Tperp - dln_B) = log(Tper0/(B0*mu0))
            diff_id = s["dln_mu_p"] - (s["dln_Tperp"] - s["dln_B"])
            rec["med_bg_ratio_offset"] = float(np.nanmedian(diff_id))
            rec["max_abs_bg_ratio_offset"] = float(np.nanmax(np.abs(diff_id)))
            m_q = s["Qicw_at_pk"].notna() & s["Qicw_bg"].notna()
            if np.sum(m_q) >= 10:
                rec["frac_Qicw_pk_pos"] = float(np.mean(s.loc[m_q, "Qicw_at_pk"] > 0))
                rec["frac_Qicw_bg_pos"] = float(np.mean(s.loc[m_q, "Qicw_bg"] > 0))
                rec["Qicw_pk_med"] = block_boot(s.loc[m_q, "Qicw_at_pk"].values, s.loc[m_q, "block10m"].values, "median", n_boot=500)
                rec["Qicw_bg_med"] = block_boot(s.loc[m_q, "Qicw_bg"].values, s.loc[m_q, "block10m"].values, "median", n_boot=500)
            key = f"{rname}__{wname}"
            tbl_ep[key] = rec
            print(f"  {key:40s} N={len(s):4d} (Na={rec['N_alpha_valid']:3d}) | dlnTperp={100*rec['dln_Tperp'][0]:+5.2f}% "
                  f"| dln_mu={100*rec['dln_mu_p'][0]:+5.2f}% [{100*rec['dln_mu_p'][1]:+5.2f},{100*rec['dln_mu_p'][2]:+5.2f}] "
                  f"| ds_p={100*rec['ds_p'][0]:+5.2f}% | dln_mu_a={100*rec['dln_mu_a'][0]:+5.2f}% "
                  f"| Ptot={rec['Ptot_ratio'][0]:.2f}x PLH={rec['PLH_ratio'][0]:.2f}x fLH={rec['fLH_ratio'][0]:.2f}x")
    out["epoch_wave_stratified"] = tbl_ep

    print("\n================ 3. PVI THRESHOLD CONVERGENCE (theta = 2, 3, 4, 6; MEDIANS & POOLED) ================")
    th_tbl = {}
    for rid, rname in reg_names.items():
        sr = dfi[dfi["regime"] == rid]
        th_tbl[rname] = {}
        q_tot = sr["Q_sh"].values
        for th, vcol, qcol in [(2, "fV_tr2", "fQ_sh_tr2"), (3, "f_pvi3_tr", "fQ_sh_tr3"),
                               (4, "f_pvi4_tr", "fQ_sh_tr4"), (6, "f_pvi6_tr", "fQ_sh_tr6")]:
            fv = float(sr[vcol].median())
            fq = float(sr[qcol].median())
            conc = fq / (fv + 1e-12)
            pfv = float(sr[vcol].mean())
            pfq = float(np.sum(q_tot * sr[qcol].values) / (np.sum(q_tot) + 1e-40))
            pconc = pfq / (pfv + 1e-12)
            th_tbl[rname][f"theta_{th}"] = {
                "med_f_vol": fv, "med_f_Qsh": fq, "ratio_of_medians_conc": conc,
                "pooled_f_vol": pfv, "pooled_f_Qsh": pfq, "pooled_conc": pconc,
            }
            print(f"  {rname:16s} theta>{th}: med fQ_SH={100*fq:5.2f}% in med f_vol={100*fv:5.2f}% ({conc:5.1f}x) "
                  f"| pooled fQ_SH={100*pfq:5.2f}% in mean f_vol={100*pfv:5.2f}% ({pconc:5.1f}x)")
    out["pvi_threshold_table"] = th_tbl

    print("\n================ 4. WINDOW CONVERGENCE (56s, 224s, 448s) & PARSEVAL Q_SH CALIBRATION ================")
    if os.path.isdir(args.psp_data_dir) and pcb is not None:
        conv_cal = run_parseval_calibration(args.psp_data_dir)
    else:
        print("  [INFO] Raw PSP CDF directory not present; preserving existing window_conv_and_parseval.")
        conv_cal = existing_out.get("window_conv_and_parseval", {})
    out["window_conv_and_parseval"] = conv_cal

    print("\n================ 5. HYBRID-PIC SIGNED 1D FOLDED & UNFOLDED FPC PROFILES & CONVERGENCE ================")
    h_df = pd.read_csv(args.hybrid_csv)
    new_profiles = compute_signed_fpc_profiles(args.sim_dir, h_df)
    fpc_profiles = _merge_profiles(existing_out.get("hybrid_fpc_signed_profiles", {}), new_profiles)
    out["hybrid_fpc_signed_profiles"] = fpc_profiles
    for name in ["ctrl_b0.3", "icw_dB0.30_b0.3", "conv_icw_grid256",
                 "kaw_dB0.30_b0.3", "conv_kaw_grid256", "kaw_Ematched_b0.3", "nosheet_kaw_dB0.30_b0.3"]:
        if name not in fpc_profiles:
            continue
        p = fpc_profiles[name]
        c_in  = p.get("Cperp_profile_in", {})
        c_out = p.get("Cperp_profile_out", {})
        s_in  = " ".join([f"[{k}]:{100*v['signed_share']:+5.1f}%" for k, v in c_in.items()])
        s_out = " ".join([f"[{k}]:{100*v['signed_share']:+5.1f}%" for k, v in c_out.items()])
        print(f"  {name:24s} | cerr={100*p['closure_err_rel']:5.2f}% net_to_rms_PiD={p['net_to_rms_PiD']:+.3f} "
              f"| Pperp_dens(in/out)={p['Pperp_dens_in']:+.2e}/{p['Pperp_dens_out']:+.2e} "
              f"| res_signed(in/out)={100*p.get('res_band_Cperp_signed_share_in',np.nan):+5.1f}%/{100*p.get('res_band_Cperp_signed_share_out',np.nan):+5.1f}%")
        print(f"     Cperp(|vpar|) IN : {s_in}")
        print(f"     Cperp(|vpar|) OUT: {s_out}")

    # Full convergence summary dict
    cv = h_df[(h_df["group"] == "conv") | (h_df["name"].isin(["icw_dB0.30_b0.3", "kaw_dB0.30_b0.3"]))]
    conv_cols = ["name", "nx", "ppc", "dt", "eta4", "rel_dEtot", "closure_err_rel", "w_ratio",
                 "f_pvi3_late", "dEth_i", "int_PiD_all", "net_to_rms_PiD", "net_to_rms_ptheta",
                 "frac_PiD_in", "conc_PiD_in", "dln_mu_in", "dln_mu_out", "dS_maxw",
                 "FPC_perp_res_signed_frac_in", "FPC_perp_res_signed_frac_out"]
    out["hybrid_convergence_table"] = cv[conv_cols].to_dict(orient="records")

    with open(os.path.join(res_dir, "postprocessed_summary.json"), "w") as f:
        json.dump(out, f, indent=2)
    print("\nSaved postprocessed_summary.json")


if __name__ == "__main__":
    main()
