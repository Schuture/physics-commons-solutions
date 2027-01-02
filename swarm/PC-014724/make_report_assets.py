#!/usr/bin/env python3
"""
Builds compact summary CSVs/JSONs and publication-grade figures inside
data/ and figures/ from completed hall_mhd and test_electrons runs.
Set PC014724_WORK to point to the working directory containing mhd/ and runs/
(defaults to ./.tmp/work if present, else ./.tmp/pc014724).
Preserves existing runs in data/{mhd_summary,electron_summaries}.json that are
not present in WORK, updating/adding all runs found in WORK.
"""
import csv, glob, json, os
import numpy as np
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.abspath(__file__))
DEFAULT_WORK = os.path.join(os.getcwd(), ".tmp", "work")
if not os.path.isdir(DEFAULT_WORK):
    DEFAULT_WORK = os.path.join(os.getcwd(), ".tmp", "pc014724")
WORK = os.environ.get("PC014724_WORK", DEFAULT_WORK)
DATA = os.path.join(ROOT, "data")
FIGS = os.path.join(ROOT, "figures")
os.makedirs(DATA, exist_ok=True)
os.makedirs(FIGS, exist_ok=True)


def load_csv(path):
    with open(path) as f:
        rows = list(csv.DictReader(f))
    if not rows:
        return {}
    out = {}
    for k in rows[0].keys():
        try:
            out[k] = np.array([float(r[k]) for r in rows])
        except ValueError:
            out[k] = [r[k] for r in rows]
    return out


def time_stratified_mw(val_a, t_a, val_b, t_b, dt_bin=0.5):
    """Stratified Mann-Whitney (van Elteren) test across dt_bin time strata.
    Positive r_pool means group A > group B within matched time bins."""
    if len(val_a) < 5 or len(val_b) < 5:
        return None
    t_all = np.concatenate([t_a, t_b])
    tmin = np.floor(np.min(t_all) / dt_bin) * dt_bin
    tmax = np.ceil(np.max(t_all) / dt_bin) * dt_bin + 1e-6
    edges = np.arange(tmin, tmax + dt_bin, dt_bin)
    num, var, wn, wd = 0.0, 0.0, 0.0, 0.0
    na_used, nb_used = 0, 0
    for lo, hi in zip(edges[:-1], edges[1:]):
        ma = (t_a >= lo) & (t_a < hi)
        mb = (t_b >= lo) & (t_b < hi)
        na, nb = int(np.sum(ma)), int(np.sum(mb))
        if na >= 2 and nb >= 2:
            u, _ = stats.mannwhitneyu(val_a[ma], val_b[mb], alternative="two-sided")
            w = 1.0 / (na + nb + 1.0)
            num += w * (u - 0.5 * na * nb)
            var += (w ** 2) * (na * nb * (na + nb + 1.0) / 12.0)
            rk = 2.0 * u / (na * nb) - 1.0
            wr = (na * nb) / (na + nb)
            wn += wr * rk
            wd += wr
            na_used += na
            nb_used += nb
    if var <= 0.0:
        return None
    z = num / np.sqrt(var)
    p = float(2.0 * (1.0 - stats.norm.cdf(abs(z))))
    return {
        "rank_biserial_strat": float(wn / wd) if wd > 0 else 0.0,
        "z": float(z),
        "p": p,
        "n_a_used": na_used,
        "n_b_used": nb_used,
    }


def summarize_events(path):
    d = load_csv(path)
    if not d:
        return {}
    kinds = {0: "entry", 1: "escape", 2: "mid_trap", 3: "open_ctrl"}
    cand_cols = ["t_ev", "dlnmu", "kappa_ad", "epar_frac", "J_norm", "J_rel",
                 "J_loc", "J_loc_rel", "J_rms_ev", "dlnB", "dtheta", "B_loc", "K_loc"]
    cols = [c for c in cand_cols if c in d]
    out = {}
    for k, nm in kinds.items():
        m = d["kind"] == k
        n = int(np.sum(m))
        row = {"n": n}
        if n > 0:
            for c in cols:
                a = d[c][m]
                row[c] = {
                    "median": float(np.median(a)),
                    "q25": float(np.percentile(a, 25)),
                    "q75": float(np.percentile(a, 75)),
                    "mean": float(np.mean(a)),
                }
        out[nm] = row

    test_cols = [c for c in ["dlnmu", "kappa_ad", "epar_frac", "J_norm", "J_rel",
                             "J_loc", "J_loc_rel", "dlnB", "dtheta"] if c in d]
    tests = {}
    for pair in [("entry", "open_ctrl"), ("escape", "open_ctrl"),
                 ("entry", "mid_trap"), ("escape", "mid_trap"),
                 ("entry", "escape"), ("escape", "entry")]:
        a_id = [k for k, v in kinds.items() if v == pair[0]][0]
        b_id = [k for k, v in kinds.items() if v == pair[1]][0]
        ma, mb = d["kind"] == a_id, d["kind"] == b_id
        na, nb = int(np.sum(ma)), int(np.sum(mb))
        if na < 5 or nb < 5:
            continue
        tp = {}
        for c in test_cols:
            xa, xb = d[c][ma], d[c][mb]
            u, p = stats.mannwhitneyu(xa, xb, alternative="two-sided")
            r_rb = 2.0 * u / (na * nb) - 1.0  # >0 means pair[0] > pair[1]
            entry_t = {
                "U": float(u),
                "p": float(p),
                "rank_biserial": float(r_rb),
                "med_ratio": float(np.median(xa) / max(1e-12, np.median(xb))),
            }
            if "t_ev" in d:
                st = time_stratified_mw(xa, d["t_ev"][ma], xb, d["t_ev"][mb], dt_bin=0.5)
                if st is not None:
                    entry_t["time_strat"] = st
            tp[c] = entry_t
        tests[f"{pair[0]}_vs_{pair[1]}"] = tp

    # Paired episode Wilcoxon test on J_rel and J_loc_rel (escape - entry)
    if "ep_id" in d and "J_rel" in d:
        ep_en = {int(ep): i for i, ep in enumerate(d["ep_id"]) if d["kind"][i] == 0 and ep >= 0}
        ep_es = {int(ep): i for i, ep in enumerate(d["ep_id"]) if d["kind"][i] == 1 and ep >= 0}
        common = sorted(set(ep_en) & set(ep_es))
        if len(common) >= 5:
            paired = {"n_pairs": len(common)}
            for c in ["J_norm", "J_rel", "J_loc_rel"]:
                diffs = np.array([d[c][ep_es[e]] - d[c][ep_en[e]] for e in common])
                w_p = 1.0
                if np.any(diffs != 0):
                    _, w_p = stats.wilcoxon(diffs)
                paired[c] = {
                    "median_diff": float(np.median(diffs)),
                    "frac_pos": float(np.mean(diffs > 0)),
                    "p_wilcoxon": float(w_p),
                }
            tests["paired_escape_minus_entry"] = paired

    out["tests"] = tests
    return out


def main():
    # Load existing summaries so partial WORK directories merge cleanly
    mhd_path = os.path.join(DATA, "mhd_summary.json")
    elec_path = os.path.join(DATA, "electron_summaries.json")
    mhd_sum = json.load(open(mhd_path)) if os.path.exists(mhd_path) else {}
    elec_sum = json.load(open(elec_path)) if os.path.exists(elec_path) else {}

    # 1. MHD summaries
    for p in sorted(glob.glob(os.path.join(WORK, "mhd", "*", "diag.csv"))):
        nm = os.path.basename(os.path.dirname(p))
        mp = os.path.join(os.path.dirname(p), "meta.txt")
        if not os.path.exists(mp):
            continue
        meta = {}
        for line in open(mp):
            parts = line.strip().split()
            if len(parts) == 2:
                try:
                    meta[parts[0]] = float(parts[1])
                except ValueError:
                    meta[parts[0]] = parts[1]
        d = load_csv(p)
        t0, t1 = meta.get("t_start", 1.5), meta.get("t_end", float(d["t"][-1]))
        msk = (d["t"] >= t0 - 1e-9) & (d["t"] <= t1 + 1e-9)
        if not np.any(msk):
            msk = np.ones_like(d["t"], dtype=bool)
        ipk = int(np.argmax(d["E_b"]))
        dEb_dt = np.gradient(d["E_b"], d["t"])
        S_B = dEb_dt + d["diss_b"]
        mhd_sum[nm] = {
            "dim": int(meta["dim"]), "N": int(meta["nx"]),
            "d_i": meta["d_i"], "nu": meta["nu"], "eta": meta["eta"],
            "db_init": meta["db_rms"], "seed": int(meta["seed"]),
            "n_frames": int(meta["n_frames"]), "t_start": t0, "t_end": t1,
            "dt_frame": meta["dt_frame"], "wall_s": meta.get("wall_s", 0.0),
            "brms_mean": float(np.mean(d["b_rms"][msk])),
            "urms_mean": float(np.mean(d["u_rms"][msk])),
            "Jrms_mean": float(np.mean(d["J_rms"][msk])),
            "Jrms_max": float(np.max(d["J_rms"])),
            "ell_corr_mean": float(np.mean(d["ell_corr"][msk])),
            "ell_J_mean": float(np.mean(d["ell_J"][msk])),
            "E_b_peak": float(d["E_b"][ipk]),
            "t_E_b_peak": float(d["t"][ipk]),
            "dE_b_window": float(d["E_b"][msk][-1] - d["E_b"][msk][0]),
            "S_B_mean_window": float(np.mean(S_B[msk])),
            "E_bal_err_max": float(np.max(np.abs(d["E_bal_err"]))),
            "divB_max": float(np.max(d["divB_max"])),
        }
        sp_p = os.path.join(os.path.dirname(p), "spectra.csv")
        if os.path.exists(sp_p):
            sp = load_csv(sp_p)
            ts = np.unique(sp["t"])
            t_pick = ts[-1]
            sm = sp["t"] == t_pick
            mhd_sum[nm]["spec_t"] = float(t_pick)
            ks, eb = sp["k"][sm], sp["E_b"][sm]
            for label, k1, k2 in [("slope_4_12", 4, 12), ("slope_8_20", 8, 20)]:
                fm = (ks >= k1) & (ks <= k2) & (eb > 1e-18)
                if np.sum(fm) >= 3:
                    sl, _ = np.polyfit(np.log10(ks[fm]), np.log10(eb[fm]), 1)
                    mhd_sum[nm][label] = float(sl)
    with open(mhd_path, "w") as f:
        json.dump(mhd_sum, f, indent=2)

    # 2. Electron summaries
    for p in sorted(glob.glob(os.path.join(WORK, "runs", "*", "summary.json"))):
        nm = os.path.basename(os.path.dirname(p))
        s = json.load(open(p))
        ep = os.path.join(os.path.dirname(p), "events.csv")
        if os.path.exists(ep):
            s["events_summary"] = summarize_events(ep)
        for cname, c in s["criteria"].items():
            gross = c["W_trap_pos"] + abs(c["W_trap_neg"]) + c["W_open_pos"] + abs(c["W_open_neg"])
            c["net_to_gross"] = float(c["W_net_tot"] / gross) if gross > 0 else 0.0
            c["eta_eff"] = float(c["f_trap_net"] / c["time_frac"]) if c["time_frac"] > 1e-6 else 0.0
            c["W_trap_net_to_gross"] = float(c["W_trap_net"] / (c["W_trap_pos"] + abs(c["W_trap_neg"]))) if (c["W_trap_pos"] + abs(c["W_trap_neg"])) > 0 else 0.0
        if s["dim"] == 2 and nm.startswith("d2_amp"):
            tag = nm[6:9]
            mk = f"d2_n128_db{tag}"
            if mk in mhd_sum:
                s["brms_mean"] = mhd_sum[mk]["brms_mean"]
                s["kappa_ad_eff"] = float(np.sqrt(s["ell_struct"] / max(1e-12, s["rho_e0"] * mhd_sum[mk]["brms_mean"])))
        if s["dim"] == 3 and nm.startswith("d3_amp"):
            tag = nm[6:9]
            mk = f"d3_n64_db{tag}"
            if mk in mhd_sum:
                s["brms_mean"] = mhd_sum[mk]["brms_mean"]
                s["kappa_ad_eff"] = float(np.sqrt(s["ell_struct"] / max(1e-12, s["rho_e0"] * mhd_sum[mk]["brms_mean"])))
        elec_sum[nm] = s
    with open(elec_path, "w") as f:
        json.dump(elec_sum, f, indent=2)

    # Save compact CSV table of all runs
    fields = ["run", "dim", "method", "db_init", "brms_mean", "alpha_e", "v0", "rho_e0", "ell_J",
              "rho_over_ell", "kappa_ad_eff", "dK_over_K0", "max_dmu_rel", "work_err",
              "c1_tf", "c1_f", "c1_lo", "c1_hi", "c1_eff", "c1_nep",
              "c2_tf", "c2_f", "c2_lo", "c2_hi", "c2_eff",
              "c3_tf", "c3_f", "c3_lo", "c3_hi", "c3_eff",
              "W_ideal", "W_hall", "W_res_perp", "W_par", "W_net", "net_to_gross"]
    with open(os.path.join(DATA, "sweep_table.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(fields)
        for nm, s in sorted(elec_sum.items()):
            c1, c2, c3 = s["criteria"]["C1_mirror"], s["criteria"]["C2_struct"], s["criteria"]["C3_spatial"]
            wi = c1["trap_work_E"]["ideal"] + c1["open_work_E"]["ideal"]
            wh = c1["trap_work_E"]["hall"] + c1["open_work_E"]["hall"]
            wr = c1["trap_work_E"]["res_perp"] + c1["open_work_E"]["res_perp"]
            wp = c1["trap_work_E"]["par"] + c1["open_work_E"]["par"]
            w.writerow([
                nm, s["dim"], s["method"], s["db_rms_init"], s.get("brms_mean", ""), s["alpha_e"], s["v0"],
                f"{s['rho_e0']:.6g}", f"{s['ell_struct']:.6g}", f"{s['rho_over_ell']:.6g}",
                f"{s.get('kappa_ad_eff', 0):.6g}", f"{s['mean_dK_over_K0']:.6g}",
                f"{s['mean_max_dmu_rel']:.6g}", f"{s['max_work_err']:.3e}",
                f"{c1['time_frac']:.5f}", f"{c1['f_trap_net']:.5f}", f"{c1['f_trap_ci95'][0]:.5f}", f"{c1['f_trap_ci95'][1]:.5f}", f"{c1['eta_eff']:.4f}", c1["n_episodes"],
                f"{c2['time_frac']:.5f}", f"{c2['f_trap_net']:.5f}", f"{c2['f_trap_ci95'][0]:.5f}", f"{c2['f_trap_ci95'][1]:.5f}", f"{c2['eta_eff']:.4f}",
                f"{c3['time_frac']:.5f}", f"{c3['f_trap_net']:.5f}", f"{c3['f_trap_ci95'][0]:.5f}", f"{c3['f_trap_ci95'][1]:.5f}", f"{c3['eta_eff']:.4f}",
                f"{wi:.5g}", f"{wh:.5g}", f"{wr:.5g}", f"{wp:.5g}", f"{c1['W_net_tot']:.5g}", f"{c1['net_to_gross']:.4e}"
            ])

    # 2b. Time-controlled entry vs escape CSV (Point 1)
    ee_rows = []
    for nm, s in sorted(elec_sum.items()):
        es = s.get("events_summary", {})
        if not es or "entry" not in es or "escape" not in es:
            continue
        if "J_rel" not in es["entry"]:
            continue
        t_ee = es.get("tests", {}).get("escape_vs_entry", {})
        if "J_norm" not in t_ee or "J_rel" not in t_ee:
            continue
        paired = es.get("tests", {}).get("paired_escape_minus_entry", {})
        st_jrel = t_ee["J_rel"].get("time_strat", {})
        ee_rows.append([
            nm, s["dim"], s["db_rms_init"], s["alpha_e"],
            es["entry"]["n"], es["escape"]["n"],
            f"{es['entry']['t_ev']['median']:.3f}", f"{es['escape']['t_ev']['median']:.3f}",
            f"{es['entry']['J_norm']['median']:.4f}", f"{es['escape']['J_norm']['median']:.4f}",
            f"{t_ee['J_norm']['rank_biserial']:+.4f}", f"{t_ee['J_norm']['p']:.3e}",
            f"{es['entry']['J_rel']['median']:.4f}", f"{es['escape']['J_rel']['median']:.4f}",
            f"{t_ee['J_rel']['rank_biserial']:+.4f}", f"{t_ee['J_rel']['p']:.3e}",
            f"{t_ee['J_loc_rel']['rank_biserial']:+.4f}", f"{t_ee['J_loc_rel']['p']:.3e}",
            f"{st_jrel.get('rank_biserial_strat', float('nan')):+.4f}",
            f"{st_jrel.get('p', float('nan')):.3e}",
            f"{paired.get('J_rel', {}).get('p_wilcoxon', float('nan')):.3e}",
        ])
    with open(os.path.join(DATA, "entry_escape_time_controlled.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["run", "dim", "db_init", "alpha_e", "n_entry", "n_escape",
                    "t_entry_med", "t_escape_med",
                    "J_raw_entry_med", "J_raw_escape_med", "r_raw", "p_raw",
                    "J_rel_entry_med", "J_rel_escape_med", "r_Jrel", "p_Jrel",
                    "r_Jloc_rel", "p_Jloc_rel", "r_time_strat", "p_time_strat", "p_wilcoxon"])
        w.writerows(ee_rows)

    # 2c. Magnetic-energy evolution & window comparison CSV (Point 2)
    win_specs = [
        ("d2_win_00_215",       "d2_n128_db030_full", 0.0, 2.15, "2.5D s42 early growing"),
        ("d2_win_00_215_nores", "d2_n128_db030_full", 0.0, 2.15, "2.5D s42 early growing (no_res)"),
        ("d2_win_00_30",        "d2_n128_db030_full", 0.0, 3.00, "2.5D s42 early T=3"),
        ("d2_win_00_30_nores",  "d2_n128_db030_full", 0.0, 3.00, "2.5D s42 early T=3 (no_res)"),
        ("d2_amp030_a400",      "d2_n128_db030",      1.5, 4.50, "2.5D s42 baseline"),
        ("d2_abl_nores",        "d2_n128_db030",      1.5, 4.50, "2.5D s42 baseline (no_res)"),
        ("d2_win_22_52",        "d2_n128_db030_full", 2.2, 5.20, "2.5D s42 post-peak decay"),
        ("d2_win_22_52_nores",  "d2_n128_db030_full", 2.2, 5.20, "2.5D s42 post-peak decay (no_res)"),
        ("d2_late_a400",        "d2_n128_db030_full", 4.5, 7.50, "2.5D s42 late decay"),
        ("d2_late_nores",       "d2_n128_db030_full", 4.5, 7.50, "2.5D s42 late decay (no_res)"),
        ("d2_seed101_a400",     "d2_n128_db030_s101", 1.5, 4.50, "2.5D s101 baseline"),
        ("d2_win22_s101_a400",  "d2_n128_db030_s101", 2.2, 5.20, "2.5D s101 post-peak decay"),
        ("d2_late_s101_a400",   "d2_n128_db030_s101", 4.5, 7.50, "2.5D s101 late decay"),
        ("d2_late_s101_nores",  "d2_n128_db030_s101", 4.5, 7.50, "2.5D s101 late decay (no_res)"),
        ("d2_seed202_a400",     "d2_n128_db030_s202", 1.5, 4.50, "2.5D s202 baseline"),
        ("d2_win22_s202_a400",  "d2_n128_db030_s202", 2.2, 5.20, "2.5D s202 post-peak decay"),
        ("d2_late_s202_a400",   "d2_n128_db030_s202", 4.5, 7.50, "2.5D s202 late decay"),
        ("d2_late_s202_nores",  "d2_n128_db030_s202", 4.5, 7.50, "2.5D s202 late decay (no_res)"),
        ("d2_grow_Eb_a400",     "d2_n128_grow_Eb",    1.5, 4.50, "2.5D u0>b0 growing E_b"),
        ("d2_grow_Eb_nores",    "d2_n128_grow_Eb",    1.5, 4.50, "2.5D u0>b0 growing E_b (no_res)"),
        ("d2_decay_Eb_a400",     "d2_n128_decay_Eb",     1.5, 4.50, "2.5D b0>u0 decaying E_b"),
        ("d2_decay_Eb_nores",    "d2_n128_decay_Eb",     1.5, 4.50, "2.5D b0>u0 decaying E_b (no_res)"),
        ("d2_grow_Jmatch_a400",  "d2_n128_grow_Jmatch",  1.5, 4.50, "2.5D J_rms-matched growing E_b (k=2..4)"),
        ("d2_grow_Jmatch_nores", "d2_n128_grow_Jmatch",  1.5, 4.50, "2.5D J_rms-matched growing E_b (k=2..4 no_res)"),
        ("d2_decay_Jmatch_a400", "d2_n128_decay_Jmatch", 1.5, 4.50, "2.5D J_rms-matched decaying E_b (k=4..5)"),
        ("d2_decay_Jmatch_nores","d2_n128_decay_Jmatch", 1.5, 4.50, "2.5D J_rms-matched decaying E_b (k=4..5 no_res)"),
        ("d2_amp060_a400",      "d2_n128_db060",      1.5, 4.50, "2.5D dB0=0.60"),
        ("d3_amp030_a400",      "d3_n64_db030",       1.5, 3.96, "3D s42 baseline"),
        ("d3_abl_nores",        "d3_n64_db030",       1.5, 3.96, "3D s42 baseline (no_res)"),
        ("d3_abl_ideal",        "d3_n64_db030",       1.5, 3.96, "3D s42 baseline (ideal)"),
        ("d3_seed101_a400",     "d3_n64_db030_s101",  1.5, 3.96, "3D s101 baseline"),
        ("d3_amp060_a400",      "d3_n64_db060",       1.5, 4.00, "3D dB0=0.60"),
    ]
    eb_rows = []
    for rname, mname, t0, t1, desc in win_specs:
        diag_p = os.path.join(WORK, "mhd", mname, "diag.csv")
        meta_p = os.path.join(WORK, "mhd", mname, "meta.txt")
        if rname not in elec_sum or not os.path.exists(diag_p) or not os.path.exists(meta_p):
            continue
        d = load_csv(diag_p)
        if not d or "t" not in d or len(d["t"]) < 2:
            continue
        t, Eb, db = d["t"], d["E_b"], d["diss_b"]
        dEb_dt = np.gradient(Eb, t)
        S_B = dEb_dt + db
        ipk = int(np.argmax(Eb))
        m = (t >= t0 - 1e-6) & (t <= t1 + 1e-6)
        frac_dec = float(np.mean(np.diff(Eb[m]) < 0))
        s = elec_sum[rname]
        c1 = s["criteria"]["C1_mirror"]
        ci = c1["f_trap_ci95"]
        tc, oc = c1["trap_channels"], c1["open_channels"]
        eb_rows.append([
            rname, desc, f"{t0:.2f}", f"{t1:.2f}", f"{t[ipk]:.2f}",
            f"{Eb[m][0]:.5f}", f"{Eb[m][-1]:.5f}", f"{Eb[m][-1]-Eb[m][0]:+.5f}",
            f"{frac_dec:.2f}", f"{np.mean(S_B[m]):+.5f}",
            f"{np.mean(d['b_rms'][m]):.4f}", f"{np.mean(d['J_rms'][m]):.4f}",
            f"{s['mean_max_dmu_rel']:.4f}", f"{s['mean_dK_over_K0']:.5f}",
            f"{c1['time_frac']:.5f}", f"{c1['f_trap_net']:+.5f}",
            f"{ci[0]:+.5f}", f"{ci[1]:+.5f}",
            f"{tc['gradB']:+.1f}", f"{tc['curv']:+.1f}",
            f"{oc['gradB']:+.1f}", f"{oc['curv']:+.1f}", f"{oc['nonad']:+.1f}",
        ])
    with open(os.path.join(DATA, "eb_evolution_windows.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["run", "description", "t0", "t1", "t_Eb_peak", "Eb_start", "Eb_end",
                    "dEb", "frac_decreasing", "S_B_mean", "brms_mean", "Jrms_mean",
                    "max_dmu_rel", "dK_over_K0", "c1_tf", "c1_f", "c1_lo", "c1_hi",
                    "trap_gradB", "trap_curv", "open_gradB", "open_curv", "open_nonad"])
        w.writerows(eb_rows)

    # 3. Figures
    # Fig 5: Entry vs Escape diagnostics using time-normalized J_rel = |J|/J_rms(t)
    avail = [(k, elec_sum[k]["events_summary"]) for k in ["d2_amp030_a400", "d3_amp030_a400"]
             if k in elec_sum and "events_summary" in elec_sum[k]]
    if avail:
        fig, axes = plt.subplots(len(avail), 5, figsize=(14.0, 3.6 * len(avail)), squeeze=False)
        j_col = "J_rel" if "J_rel" in avail[0][1]["entry"] else "J_norm"
        cols = ["dlnmu", "dtheta", "kappa_ad", j_col, "dlnB"]
        titles = [r"$|\Delta\ln\mu|$", r"$|\Delta\theta|$", r"$\kappa_{\rm ad}$",
                  r"$|\mathbf{J}|/J_{\rm rms}(t)$" if j_col == "J_rel" else r"$|\mathbf{J}|$",
                  r"$|\Delta\ln B|$"]
        cats = ["entry", "escape", "mid_trap", "open_ctrl"]
        clrs = ["#d95f02", "#7570b3", "#1b9e77", "#666666"]
        for ri, (nm, es) in enumerate(avail):
            for ci, (col, ttl) in enumerate(zip(cols, titles)):
                ax = axes[ri, ci]
                meds, lo, hi = [], [], []
                for c in cats:
                    if c in es and es[c].get("n", 0) > 0 and col in es[c]:
                        m = es[c][col]["median"]
                        meds.append(m); lo.append(m - es[c][col]["q25"]); hi.append(es[c][col]["q75"] - m)
                    else:
                        meds.append(0); lo.append(0); hi.append(0)
                x = np.arange(len(cats))
                ax.bar(x, meds, yerr=[lo, hi], color=clrs, capsize=3, alpha=0.88)
                ax.set_xticks(x); ax.set_xticklabels(["Entry", "Escape", "Mid-trap", "Open"], rotation=20, fontsize=8)
                ax.set_title(f"{nm}: {ttl}", fontsize=9)
                ax.grid(alpha=0.3, axis="y")
        plt.tight_layout(); plt.savefig(os.path.join(FIGS, "fig5_entry_escape_causes.png"), dpi=160); plt.close()

    # Fig 8: Revision diagnostics — Point 1 (raw vs time-normalized J) and Point 2 (E_b evolution & windows)
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.8))

    # Panel (a): Point 1 raw vs J_rel vs J_loc_rel rank-biserial r (escape > entry)
    p1_order = [
        ("d2_amp030_a400",    "2.5D s42 (0.30)"),
        ("d2_seed101_a400",   "2.5D s101 (0.30)"),
        ("d2_seed202_a400",   "2.5D s202 (0.30)"),
        ("d2_abl_ideal",      "2.5D ideal"),
        ("d2_amp060_a400",    "2.5D dB=0.60"),
        ("d2_late_a400",      "2.5D s42 late"),
        ("d2_late_s101_a400", "2.5D s101 late"),
        ("d2_late_s202_a400", "2.5D s202 late"),
        ("d3_amp030_a400",    "3D s42 (0.30)"),
        ("d3_seed101_a400",   "3D s101 (0.30)"),
        ("d3_seed202_a400",   "3D s202 (0.30)"),
        ("d3_abl_ideal",      "3D ideal"),
        ("d3_amp060_a400",    "3D dB=0.60"),
    ]
    labels_a, r_raw_a, r_rel_a, r_loc_a = [], [], [], []
    for k, lbl in p1_order:
        if k in elec_sum and "events_summary" in elec_sum[k]:
            ee = elec_sum[k]["events_summary"].get("tests", {}).get("escape_vs_entry", {})
            if "J_norm" in ee and "J_rel" in ee:
                labels_a.append(lbl)
                r_raw_a.append(ee["J_norm"]["rank_biserial"])
                r_rel_a.append(ee["J_rel"]["rank_biserial"])
                r_loc_a.append(ee["J_loc_rel"]["rank_biserial"])
    if labels_a:
        y = np.arange(len(labels_a))
        ax = axes[0]
        ax.axvline(0.0, color="k", lw=0.9, ls="--")
        ax.scatter(r_raw_a, y + 0.18, color="#d95f02", marker="o", s=34, label=r"Raw $|\mathbf{J}|$ (confounded)")
        ax.scatter(r_rel_a, y,        color="#1b9e77", marker="s", s=34, label=r"Window-max $|\mathbf{J}|/J_{\rm rms}(t)$")
        ax.scatter(r_loc_a, y - 0.18, color="#7570b3", marker="^", s=30, label=r"Point $|\mathbf{J}(t_{\rm ev})|/J_{\rm rms}(t_{\rm ev})$")
        ax.set_yticks(y); ax.set_yticklabels(labels_a, fontsize=8)
        ax.invert_yaxis()
        ax.set_xlabel("Rank-biserial $r$ (escape > entry)")
        ax.set_title("(a) Escape vs. entry current density")
        ax.set_xlim(-0.22, 0.42)
        ax.grid(alpha=0.3, axis="x")
        ax.legend(fontsize=7.2, loc="lower right")

    # Panel (b): E_b(t) evolution in 2.5D baseline, 3D baseline, initial-r_A grow/decay
    ax = axes[1]
    curves_b = [
        ("d2_n128_db030_full", "2.5D s42 (baseline)", "#1f77b4", "-"),
        ("d2_n128_grow_Eb",    r"2.5D growing $E_b$ ($r_A>1$)", "#2ca02c", "--"),
        ("d2_n128_decay_Eb",   r"2.5D decaying $E_b$ ($r_A<1$)", "#d62728", "-."),
        ("d3_n64_db030",       "3D s42 (baseline)", "#9467bd", ":"),
    ]
    for mnm, lbl, col, ls in curves_b:
        dp = os.path.join(WORK, "mhd", mnm, "diag.csv")
        if os.path.exists(dp):
            dd = load_csv(dp)
            ax.plot(dd["t"], dd["E_b"], color=col, ls=ls, lw=1.7, label=lbl)
    ax.axvspan(1.5, 4.5, color="#1f77b4", alpha=0.08, label="[1.5, 4.5] baseline")
    ax.axvspan(4.5, 7.5, color="gray", alpha=0.10, label="[4.5, 7.5] late")
    ax.axvline(2.152, color="#1f77b4", ls=":", lw=1.0)
    ax.annotate(r"$t_{\rm peak}=2.15$", xy=(2.152, 0.04998), xytext=(0.15, 0.0555),
                arrowprops=dict(arrowstyle="->", color="#1f77b4", lw=0.9),
                fontsize=7.5, color="#1f77b4")
    ax.set_xlabel(r"$t / \tau_A$")
    ax.set_ylabel(r"Magnetic energy $E_b(t)$")
    ax.set_title(r"(b) Magnetic-energy evolution $E_b(t)$")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=7.0, loc="upper right")

    # Panel (c): C1 f_trap_net (95% CI) across windows, seeds, and initial-r_A/k-band runs
    ax = axes[2]
    p2_items = [
        ("d2_win_00_215",     "s42 [0, 2.15] (grow)",   "#1f77b4"),
        ("d2_amp030_a400",    "s42 [1.5, 4.5] (base)",  "#1f77b4"),
        ("d2_win_22_52",      "s42 [2.2, 5.2] (decay)", "#1f77b4"),
        ("d2_late_a400",      "s42 [4.5, 7.5] (late)",  "#1f77b4"),
        ("d2_seed101_a400",   "s101 [1.5, 4.5]",        "#ff7f0e"),
        ("d2_late_s101_a400", "s101 [4.5, 7.5] (late)", "#ff7f0e"),
        ("d2_seed202_a400",   "s202 [1.5, 4.5]",        "#8c564b"),
        ("d2_late_s202_a400", "s202 [4.5, 7.5] (late)", "#8c564b"),
        ("d2_grow_Eb_a400",   "u0>b0 grow E_b (res)",   "#2ca02c"),
        ("d2_grow_Eb_nores",  "u0>b0 grow E_b (noE∥)",  "#2ca02c"),
        ("d2_decay_Eb_a400",      "b0>u0 decay E_b (res)",    "#d62728"),
        ("d2_decay_Eb_nores",     "b0>u0 decay E_b (noE∥)",   "#d62728"),
        ("d2_grow_Jmatch_a400",   "J-match grow k=2..4 (res)",  "#17becf"),
        ("d2_decay_Jmatch_a400",  "J-match decay k=4..5 (res)", "#e377c2"),
        ("d3_amp030_a400",        "3D s42 [1.5, 4.0]",        "#9467bd"),
    ]
    lbls_c, vals_c, lo_c, hi_c, cols_c = [], [], [], [], []
    for k, lbl, col in p2_items:
        if k in elec_sum:
            c1 = elec_sum[k]["criteria"]["C1_mirror"]
            f = c1["f_trap_net"]
            ci = c1["f_trap_ci95"]
            lbls_c.append(lbl); vals_c.append(f)
            lo_c.append(max(0.0, f - ci[0])); hi_c.append(max(0.0, ci[1] - f))
            cols_c.append(col)
    if lbls_c:
        yc = np.arange(len(lbls_c))
        ax.axvline(0.0, color="k", lw=0.9, ls="--")
        for i in range(len(lbls_c)):
            ax.errorbar(vals_c[i], yc[i], xerr=[[lo_c[i]], [hi_c[i]]], fmt="o",
                        color=cols_c[i], capsize=2.5, ms=4.5)
        ax.set_yticks(yc); ax.set_yticklabels(lbls_c, fontsize=7.6)
        ax.invert_yaxis()
        ax.set_xlabel(r"C1 $f_{\rm trap}^{\rm net}$ (95% CI)")
        ax.set_title(r"(c) C1 trapped share vs. window & $\dot{E}_b$")
        ax.grid(alpha=0.3, axis="x")

    plt.tight_layout()
    plt.savefig(os.path.join(FIGS, "fig8_revision_checks.png"), dpi=160)
    plt.close()

    print(f"Updated {len(mhd_sum)} MHD summaries, {len(elec_sum)} electron summaries, "
          f"{len(ee_rows)} time-controlled event rows, {len(eb_rows)} E_b-window rows, and fig5/fig8.")


if __name__ == "__main__":
    main()
