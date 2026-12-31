"""Sub-question 2 for PC-012791:
Cross-code discordance audit & misclassification of BH-forming explosions (Ch 1/Ch 2)
and silent implosions (Ch 4) across 3 published multi-D suites (73 simulations):
  - Burrows+2025 (2412.07831 Table 1): 21 3D Fornax SFHo models (Ch 1/2/3/4 + NS)
  - Eggenberger Andersen+2026 (2605.01405): 23 2D FLASH SFHo models (18 BHSNe + 5 non-BH)
  - Maltsev+2025 (2503.23856 Tables 2, 7 & 8): 29 3D Garching+Monash models
Plus Warren_2020 FLASH+STIR (SFHo, 200 Sukhbold+2016 progenitors x {a1.23, a1.25, a1.27})
convection-parameter failure-rate sensitivity (loaded from local HDF5 files if present,
else from the verified summary table warren_2020_summary.json) and documented
cross-code/dimensionality/progenitor-set flips.

Note on Maltsev+2025 Table 2:
  xi_2.5 = 0.314 and M_CO = 5.6 Msun are LOWER thresholds (below which a star is
  predicted to explode), NOT upper cuts above which it fails. Only xi_2.5 > 0.544 and
  M_CO > 16.2 Msun are Table 2 upper failed-SN thresholds; models in between fall in
  the overlap region resolved by (s_c, mu_4 M_4, mu_4). Separately, Maltsev+2025 also
  report a single-parameter failed-SN cut at xi_2.5 > 0.38.
"""
from __future__ import annotations
import glob
import json
import os
import re
import numpy as np

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
W20_ROOT = os.environ.get("WARREN_2020_DIR", "")
W20_SUMMARY = os.path.join(OUT_DIR, "warren_2020_summary.json")


def maltsev_full_predict(row, thr):
    """Exact Maltsev+2025 Table 2 + Eq. (6) classifier. Returns 1 (explode) or 0 (failed SN)."""
    xi = row["xi_25"]
    sc = row["s_c"]
    mco = row["M_CO"]
    mm = row["mu4M4"]
    m4 = row["mu4"]
    sn_flags = []
    fn_flags = []
    if xi is not None:
        if xi < thr["xi_25"][0]: sn_flags.append("xi")
        elif xi > thr["xi_25"][1]: fn_flags.append("xi")
    if sc is not None:
        if sc < thr["s_c"][0]: sn_flags.append("sc")
        elif sc > thr["s_c"][1]: fn_flags.append("sc")
    if mco is not None:
        if mco < thr["M_CO"][0]: sn_flags.append("MCO")
        elif mco > thr["M_CO"][1]: fn_flags.append("MCO")
    if sn_flags and not fn_flags:
        return 1
    if fn_flags and not sn_flags:
        return 0
    if mm is not None and m4 is not None:
        if mm < thr["mu4M4"][0]:
            return 1
        if mm > thr["mu4M4"][1]:
            return 0
        return 0 if (m4 < thr["k1"] + thr["k2"] * mm) else 1
    return 1 if sn_flags else 0


def best_xi_threshold(xis, y_bh):
    """Find xi_2.5 threshold maximizing binary accuracy (1 = BH/failed, 0 = NS/exploding).

    Returns (left_edge_cut, best_acc, plateau_lo, plateau_hi, midpoint_cut).
    Left-edge tie-breaking is retained for the conservative cross-suite span benchmark
    (0.110), while the full optimal-accuracy plateau and midpoint are reported alongside.
    """
    xis = np.asarray(xis, dtype=float)
    y_bh = np.asarray(y_bh, dtype=int)
    cands = np.linspace(0.05, 0.85, 801)
    accs = np.array([float(np.mean((xis >= c).astype(int) == y_bh)) for c in cands])
    best_acc = float(np.max(accs))
    opt = cands[np.isclose(accs, best_acc, atol=1e-12)]
    p_lo, p_hi = float(opt[0]), float(opt[-1])
    return p_lo, best_acc, p_lo, p_hi, 0.5 * (p_lo + p_hi)


def load_warren_2020():
    """Load Warren_2020 STIR statistics from HDF5 files if available, else warren_2020_summary.json."""
    w20_stats = {}
    has_h5 = bool(W20_ROOT) and all(
        len(glob.glob(os.path.join(W20_ROOT, f"stir_{a}", "*.h5"))) == 200
        for a in ("a1.23", "a1.25", "a1.27")
    )
    if has_h5:
        import h5py
        source_mode = "hdf5_direct"
        for alpha in ("a1.23", "a1.25", "a1.27"):
            fs = sorted(glob.glob(os.path.join(W20_ROOT, f"stir_{alpha}", "*.h5")))
            failed_m = []
            for f in fs:
                m = float(re.search(r"_m([0-9.]+)\.h5", f).group(1))
                with h5py.File(f, "r") as h:
                    if float(h["sim_data"]["expl_energy"][-1, 1]) == 0.0:
                        failed_m.append(m)
            w20_stats[alpha] = {
                "n_fail": len(failed_m), "n_tot": len(fs),
                "fail_frac": round(len(failed_m) / len(fs), 3),
                "max_fail_M": max(failed_m), "min_fail_M": min(failed_m),
            }
    else:
        source_mode = "warren_2020_summary.json"
        with open(W20_SUMMARY) as f:
            summ = json.load(f)
        for alpha in ("a1.23", "a1.25", "a1.27"):
            rows = summ["runs"][alpha]
            failed_m = [r["M_ZAMS"] for r in rows if r["failed"]]
            w20_stats[alpha] = {
                "n_fail": len(failed_m), "n_tot": len(rows),
                "fail_frac": round(len(failed_m) / len(rows), 3),
                "max_fail_M": max(failed_m), "min_fail_M": min(failed_m),
            }
    return w20_stats, source_mode


def main():
    with open(os.path.join(OUT_DIR, "catalog_outcomes.json")) as f:
        cat = json.load(f)
    with open(os.path.join(OUT_DIR, "channel_model_results.json")) as f:
        cm = json.load(f)
    thr = cat["maltsev_2025"]["thresholds_table2"]
    mv29 = cat["maltsev_2025"]["models_3d_29"]
    bv21 = cat["burrows_2025_table1"]
    ea23 = cat["eggenberger_andersen_2026"]["models_23"]

    # --- [1] Maltsev+2025 Table 2 full rule on its own 29 3D models ---
    print("=== [1] Maltsev+2025 Table 2 + Eq.(6) on 29 3D Garching+Monash models ===")
    mv_errs = []
    for r in mv29:
        pred = maltsev_full_predict(r, thr)
        if pred != r["ff"]:
            mv_errs.append({
                "model": r["model"], "group": r["group"], "true_ff": r["ff"], "pred_ff": pred,
                "xi_25": r["xi_25"], "M_CO": r["M_CO"], "s_c": r["s_c"], "mu4M4": r["mu4M4"],
            })
    mv_acc = (len(mv29) - len(mv_errs)) / len(mv29)
    print(f"  Accuracy: {len(mv29)-len(mv_errs)}/{len(mv29)} = {mv_acc*100:.1f}% (misses: {[e['model'] for e in mv_errs]})")
    mv_xi = [r for r in mv29 if r["xi_25"] is not None]
    mv_oo11 = sum(((r["xi_25"] <= 0.45) == (r["ff"] == 1)) for r in mv_xi)
    mv_xi38 = sum(((r["xi_25"] <= 0.38) == (r["ff"] == 1)) for r in mv_xi)
    print(f"  Maltsev (n={len(mv_xi)} w/ xi): OO11(0.45)={mv_oo11}/{len(mv_xi)} ({mv_oo11/len(mv_xi)*100:.1f}%), xi<=0.38={mv_xi38}/{len(mv_xi)} ({mv_xi38/len(mv_xi)*100:.1f}%)")
    mv_solar = [r for r in mv_xi if r["model"].startswith("s")]
    mv_pop3 = [r for r in mv_xi if r["model"].startswith("z")]
    print(f"  Pop III ('z') breakdown: {sum(maltsev_full_predict(r,thr)==r['ff'] for r in mv_pop3)}/{len(mv_pop3)} | Solar-Z ('s'): {sum(maltsev_full_predict(r,thr)==r['ff'] for r in mv_solar)}/{len(mv_solar)}")

    # --- [2] Channel confusion on Burrows+2025 (21 3D Fornax SFHo) ---
    # Only genuine failed-SN cuts: OO11 (xi>0.45), Maltsev single-cut (xi>0.38),
    # and Maltsev Table 2 upper threshold (xi>0.544). (xi=0.314 is a LOWER SN threshold!)
    print("\n=== [2] Classifier Confusion Matrix on Burrows+2025 (21 3D Fornax SFHo) ===")
    bv_conf = {}
    for cname, crit in [
        ("OO11_xi>0.45",             lambda r: r["xi_25"] > 0.45),
        ("Maltsev_xi>0.38",          lambda r: r["xi_25"] > 0.38),
        ("Maltsev_T2_upper_xi>0.544", lambda r: r["xi_25"] > 0.544),
    ]:
        by_ch = {}
        for r in bv21:
            ch = r["channel"]
            by_ch.setdefault(ch, [0, 0])
            by_ch[ch][1] += 1
            by_ch[ch][0] += int(crit(r))
        expl_ok = sum(int(not crit(r)) for r in bv21 if r["channel"] in ("NS", "BH_Ch1_BHSN", "BH_Ch2_fallback"))
        fail_ok = sum(int(crit(r)) for r in bv21 if r["channel"] in ("BH_Ch3_aborted", "BH_Ch4_silent"))
        bh_ok = sum(int(crit(r) == (r["channel"] != "NS")) for r in bv21)
        bv_conf[cname] = {
            "by_channel_pred_fail": by_ch,
            "acc_expl_vs_nonexpl": round((expl_ok + fail_ok) / 21, 4),
            "acc_anyBH_vs_NS": round(bh_ok / 21, 4),
        }
        print(f"  {cname:26s} | expl/non-expl={(expl_ok+fail_ok)}/21 ({(expl_ok+fail_ok)/21*100:.1f}%) | anyBH/NS={bh_ok}/21 ({bh_ok/21*100:.1f}%) | pred_fail: Ch1={by_ch['BH_Ch1_BHSN']}, Ch2={by_ch['BH_Ch2_fallback']}, Ch3={by_ch['BH_Ch3_aborted']}, Ch4={by_ch['BH_Ch4_silent']}, NS={by_ch['NS']}")

    # Faithful Maltsev Table 2 tri-state xi_2.5 breakdown on Burrows+2025
    bv_t2_tristate = {}
    for ch in ("NS", "BH_Ch1_BHSN", "BH_Ch2_fallback", "BH_Ch3_aborted", "BH_Ch4_silent"):
        sub = [r for r in bv21 if r["channel"] == ch]
        bv_t2_tristate[ch] = {
            "n": len(sub),
            "definitive_SN_xi<0.314": sum(r["xi_25"] < 0.314 for r in sub),
            "overlap_0.314_to_0.544": sum(0.314 <= r["xi_25"] <= 0.544 for r in sub),
            "definitive_fail_xi>0.544": sum(r["xi_25"] > 0.544 for r in sub),
        }
    print("  Maltsev Table 2 tri-state (xi_2.5 only) on B25:", bv_t2_tristate)

    # --- [3] Misclassification of EA26 18 BHSNe (Ch 1, ALL 23 revive shocks!) ---
    # Faithful rules only: OO11 > 0.45, Maltsev single-cut > 0.38, Maltsev Table 2 UPPER
    # thresholds (xi > 0.544, M_CO > 16.2, and their union), plus Table 2 lower/overlap breakdown!
    print("\n=== [3] Misclassification of EA26 (23 2D FLASH SFHo: ALL 23 revive shock, 18 BHSNe) ===")
    ea_conf = {}
    ea_18 = [r for r in ea23 if r["outcome"] == "BHSN_Ch1"]
    for cname, crit, has_all23 in [
        ("OO11_xi>0.45",                   lambda r: r["xi_25"] > 0.45, True),
        ("Maltsev_xi>0.38",                lambda r: r["xi_25"] > 0.38, True),
        ("Maltsev_T2_upper_xi>0.544",      lambda r: r["xi_25"] > 0.544, True),
        ("Maltsev_T2_upper_MCO>16.2",      lambda r: (r["M_CO"] is not None and r["M_CO"] > 16.2), False),
        ("Maltsev_T2_upper_xi_or_MCO",     lambda r: (r["xi_25"] > 0.544) or (r["M_CO"] is not None and r["M_CO"] > 16.2), False),
    ]:
        n_mis = sum(int(crit(r)) for r in ea_18)
        n_all = sum(int(crit(r)) for r in ea23) if has_all23 else None
        ea_conf[cname] = {
            "BHSN_misclassified_as_failed": f"{n_mis}/18",
            "frac": round(n_mis / 18, 4),
            "all23_pred_failed": (f"{n_all}/23" if has_all23 else "N/A (M_CO only digitized for 18 BHSNe)"),
        }
        all_str = f"{n_all}/23" if has_all23 else "N/A (M_CO only for 18 BHSNe)"
        print(f"  {cname:28s}: {n_mis:2d}/18 ({n_mis/18*100:5.1f}%) of Ch 1 BHSNe predicted 'failed SN' (all 23: {all_str})")

    # Exact Maltsev Table 2 tri-state breakdown on EA26 18 BHSNe (using xi_2.5 and M_CO)
    ea18_t2_tristate = {
        "definitive_failed_xi>0.544_or_MCO>16.2": {
            "count": sum((r["xi_25"] > 0.544) or (r["M_CO"] > 16.2) for r in ea_18),
            "frac": round(sum((r["xi_25"] > 0.544) or (r["M_CO"] > 16.2) for r in ea_18) / 18, 4),
            "models": [r["M_ZAMS"] for r in ea_18 if (r["xi_25"] > 0.544) or (r["M_CO"] > 16.2)],
        },
        "definitive_SN_xi<0.314_or_MCO<5.6": {
            "count": sum((r["xi_25"] < 0.314) or (r["M_CO"] < 5.6) for r in ea_18),
            "frac": round(sum((r["xi_25"] < 0.314) or (r["M_CO"] < 5.6) for r in ea_18) / 18, 4),
            "models": [r["M_ZAMS"] for r in ea_18 if (r["xi_25"] < 0.314) or (r["M_CO"] < 5.6)],
            "note": "All 3 have M_CO < 5.6 Msun (4.95, 4.89, 5.33); 0/18 have xi_2.5 < 0.314. Predicted to explode (correct for shock revival, but binary classifier does not flag BH formation).",
        },
        "overlap_unclassified_without_sc_mu4_M4": {
            "count": sum((0.314 <= r["xi_25"] <= 0.544) and (5.6 <= r["M_CO"] <= 16.2) for r in ea_18),
            "frac": round(sum((0.314 <= r["xi_25"] <= 0.544) and (5.6 <= r["M_CO"] <= 16.2) for r in ea_18) / 18, 4),
            "models": [r["M_ZAMS"] for r in ea_18 if (0.314 <= r["xi_25"] <= 0.544) and (5.6 <= r["M_CO"] <= 16.2)],
        },
    }
    print("  Maltsev Table 2 tri-state on EA26 18 BHSNe:",
          {k: v["count"] for k, v in ea18_t2_tristate.items()})

    # --- [4] Leave-one-suite-out xi_2.5 threshold transfer across the 3 suites ---
    suites_bh = {
        "Maltsev25_27": ([r["xi_25"] for r in mv_xi], [1 - r["ff"] for r in mv_xi]),
        "Burrows25_21": ([r["xi_25"] for r in bv21], [int(r["channel"] != "NS") for r in bv21]),
        "EA26_22":      ([r["xi_25"] for r in ea23 if r["outcome"] != "evolving_2s"],
                         [int(r["outcome"] == "BHSN_Ch1") for r in ea23 if r["outcome"] != "evolving_2s"]),
    }
    print("\n=== [4] Leave-One-Suite-Out xi_2.5 Transfer (target: BH-forming vs NS) ===")
    loso = {}
    for test_name in suites_bh:
        tx, ty = suites_bh[test_name]
        tr_x = sum((suites_bh[k][0] for k in suites_bh if k != test_name), [])
        tr_y = sum((suites_bh[k][1] for k in suites_bh if k != test_name), [])
        cut, tr_acc, _, _, _ = best_xi_threshold(tr_x, tr_y)
        te_acc = float(np.mean((np.array(tx) >= cut).astype(int) == np.array(ty)))
        self_cut, self_acc, p_lo, p_hi, p_mid = best_xi_threshold(tx, ty)
        loso[test_name] = {
            "train_cut": round(cut, 3), "train_acc": round(tr_acc, 3),
            "test_acc": round(te_acc, 3), "self_cut": round(self_cut, 3),
            "self_cut_plateau": [round(p_lo, 3), round(p_hi, 3)],
            "self_cut_midpoint": round(p_mid, 3),
            "self_acc": round(self_acc, 3),
        }
        print(f"  Hold out {test_name:13s}: train_cut={cut:.3f} (tr_acc={tr_acc*100:.1f}%) -> test_acc={te_acc*100:.1f}% | self_cut={self_cut:.3f} (plateau [{p_lo:.3f}, {p_hi:.3f}], mid={p_mid:.3f}, self_acc={self_acc*100:.1f}%)")

    # --- [5] Warren_2020 FLASH+STIR (SFHo, 200 Sukhbold+2016 progs each) ---
    w20_stats, w20_mode = load_warren_2020()
    print(f"\n=== [5] Warren_2020 FLASH+STIR (SFHo, 200 Sukhbold+2016 progs each; loaded via {w20_mode}) ===")
    for alpha in ("a1.23", "a1.25", "a1.27"):
        st = w20_stats[alpha]
        print(f"  stir_{alpha}: {st['n_fail']:2d}/{st['n_tot']} ({st['fail_frac']*100:4.1f}%) failed, M_fail=[{st['min_fail_M']:.2f}, {st['max_fail_M']:.1f}] Msun")
    print(f"  Delta(fail_frac) for alpha_MLT 1.23 -> 1.27: {(w20_stats['a1.23']['fail_frac'] - w20_stats['a1.27']['fail_frac'])*100:.1f} pp")

    # --- [6] Documented cross-code / dimensionality / progenitor-set discordances ---
    discordance = [
        {
            "progenitor": "s40WH07 (xi_2.5 = 0.544)",
            "model_A": "Burrows+2025 3D Fornax (SFHo): Ch 1 BHSN (E_exp=1.75 B, t_BH=1.76 s, M_G=9.0 Msun)",
            "model_B": "Walk+2020 / Janka 2025 (2502.14836 Sec 5.0.2) 3D Vertex (LS220): Ch 4 silent failed SN (ff=0)",
            "confounders": "Code + neutrino transport + EOS (SFHo vs LS220)",
            "source": "2412.07831 Table 1; 2503.23856 Table 7; 2502.14836 Sec 5.0.2",
        },
        {
            "progenitor": "SRO 0.95 (stripped 39 Msun, xi_2.5 = 0.75, SRO m*/m_n = 0.95 EOS)",
            "model_A": "Eggenberger Andersen+2026 2D FLASH (SRO 0.95): Ch 1 BHSN, t_BH = 0.62 s (0.50 s at 2x res)",
            "model_B": "Kovalenko+2026 in prep (cited in 2605.01405 Sec 4.3, p. 16) 3D (SRO 0.95): Ch 1 BHSN, t_BH ~ 1.0 s",
            "confounders": "Dimension (2D vs 3D, +61%) + resolution (2x shifts 2D t_BH by -19%)",
            "source": "2605.01405 Sec 4.3 (p. 16)",
        },
        {
            "progenitor": "High-compactness Sukhbold+2016/2018 (M_ZAMS~25-40 Msun)",
            "model_A": "Nakamura+2015 2D (IDSA + leakage, LS220): mostly failed (non-exploding)",
            "model_B": "Vartanyan & Burrows 2023 2D (Fornax, SFHo): mostly exploding (Ch 1 BHSNe / NS)",
            "confounders": "Code + neutrino transport + EOS (LS220 vs SFHo) + progenitor set",
            "source": "2501.06784 (Boccioli+2025)",
        },
        {
            "progenitor": "s14 vs s14.07 (M_ZAMS~14 Msun, xi_2.5=0.112 vs 0.130)",
            "model_A": "Monash 3D s14: failed SN (ff=0) despite low xi_2.5=0.112, M_CO=2.53",
            "model_B": "Monash 3D s14.07: successful SN (ff=1) at xi_2.5=0.130, M_CO=2.56",
            "confounders": "Same code, tiny progenitor perturbation (stochasticity / Si-O shell)",
            "source": "2503.23856 Table 8",
        },
        {
            "progenitor": "Solar-Z 20 Msun (EA26/S18 vs Burrows25/S16)",
            "model_A": "EA26 2D FLASH SFHo M=20 (Sukhbold+2018 M/10, xi_2.5=0.428): Ch 1 BHSN (M_BH=2.78 Msun)",
            "model_B": "Burrows25 3D Fornax SFHo M=20 (Sukhbold+2016, xi_2.5=0.28): NS (M_G=1.865 Msun, E=0.983 B)",
            "confounders": "Stellar-evolution progenitor set (Sukhbold+2018 vs Sukhbold+2016; 2605.01405 Sec II.3 shows M/1 and M/10 overlap near 20 Msun at xi=0.40-0.46) -> xi_2.5 shifts by +0.148",
            "source": "2605.01405 Fig. 1, Fig. 12 & Sec II.3; 2412.07831 Table 1",
        },
    ]

    sw = cm["sensitivity_sweeps"]
    self_cuts = [loso[k]["self_cut"] for k in loso]
    self_mids_raw = [0.5 * (loso[k]["self_cut_plateau"][0] + loso[k]["self_cut_plateau"][1]) for k in loso]
    self_mids = [loso[k]["self_cut_midpoint"] for k in loso]
    cut_span = max(self_cuts) - min(self_cuts)
    mid_span = max(self_mids_raw) - min(self_mids_raw)
    t_sro_diff_2d3d = (1.0 - 0.62) / 0.62
    t_s40_eos_dd2_ls180 = (1.03 - 0.40) / 0.81
    t_s40_eos_sro_sfho = (0.81 - 0.58) / 0.81
    t_ea25_2d_sM_rel = (1.45 - 0.93) / 0.93
    print("\n=== [6] Head-to-Head: Code/Dim/Progenitor-Set Width vs Model EOS Shift Estimates ===")
    print(f"  Cross-suite xi_2.5 self-cut span (Maltsev/Burrows/EA26): left-edge {self_cuts} (span = {cut_span:.3f}, conservative); plateau midpoints {self_mids} (span = {mid_span:.3f})")
    print(f"  Model EOS dxi_2.5 (Ch1 baseline): s_M={sw['sM_span_m0.55_minus_m0.95']['baseline']['dxi_Ch1']:+.3f}, s_P={sw['sP_span_P150_minus_P100']['baseline']['dxi_Ch1']:+.3f}, DD2-LS220={sw['DD2_minus_LS220']['baseline']['dxi_Ch1']:+.3f}, DD2-LS180={sw['DD2_minus_LS180']['baseline']['dxi_Ch1']:+.3f}, SRO-SFHo={sw['SRO_minus_SFHo']['baseline']['dxi_Ch1']:+.3f}")
    print(f"  Model EOS dxi_2.5 (Ch3 baseline): s_M={sw['sM_span_m0.55_minus_m0.95']['baseline']['dxi_Ch3']:+.3f}, s_P={sw['sP_span_P150_minus_P100']['baseline']['dxi_Ch3']:+.3f}, DD2-LS220={sw['DD2_minus_LS220']['baseline']['dxi_Ch3']:+.3f}, DD2-LS180={sw['DD2_minus_LS180']['baseline']['dxi_Ch3']:+.3f}, SRO-SFHo={sw['SRO_minus_SFHo']['baseline']['dxi_Ch3']:+.3f}")
    print(f"  SRO 0.95 t_BH 2D->3D shift: +61% (0.62->1.0 s; 2x res -19% 0.62->0.50 s) vs EA25 60 Msun 2D s_M (m0.95->m0.55) +{t_ea25_2d_sM_rel*100:.0f}% (0.93->1.45 s) & s40WH07 1D SFHo->SRO +28% of SRO (+40% of SFHo) / LS180->DD2 +78% of SRO (+158% of LS180)")

    out = {
        "maltsev_29_audit": {
            "accuracy": round(mv_acc, 4), "n_correct": len(mv29) - len(mv_errs), "n_total": len(mv29),
            "misses": mv_errs,
            "oo11_045_acc": round(mv_oo11 / len(mv_xi), 4),
            "xi_038_acc": round(mv_xi38 / len(mv_xi), 4),
        },
        "burrows_21_confusion": bv_conf,
        "burrows_21_maltsev_T2_tristate": bv_t2_tristate,
        "ea26_23_confusion": ea_conf,
        "ea26_18_maltsev_T2_tristate": ea18_t2_tristate,
        "loso_xi_transfer": loso,
        "warren_2020_stir": w20_stats,
        "warren_2020_source": w20_mode,
        "documented_discordances": discordance,
        "head_to_head": {
            "cross_suite_self_cuts": loso,
            "self_cut_span_xi25": round(cut_span, 3),
            "self_cut_midpoint_span_xi25": round(mid_span, 3),
            "self_cut_span_note": (
                "self_cut_span_xi25=0.110 uses conservative left-edge tie-breaking on Burrows+2025's "
                "optimal-accuracy plateau [0.311, 0.450] (Maltsev25 [0.365, 0.400], EA26 [0.421, 0.428]); "
                "plateau-midpoint tie-breaking narrows the span to 0.044 (0.381 to 0.424)."
            ),
            "SRO095_2D_to_3D_tBH_rel": round(t_sro_diff_2d3d, 3),
            "SRO095_2D_res2x_tBH_rel": round((0.50 - 0.62) / 0.62, 3),
            "EA25_60Msun_2D_sM_m095_to_m055_tBH_rel": round(t_ea25_2d_sM_rel, 3),
            "s40_EOS_LS180_to_DD2_rel_SRO": round(t_s40_eos_dd2_ls180, 3),
            "s40_EOS_SFHo_to_SRO_rel_SRO": round(t_s40_eos_sro_sfho, 3),
            "prog_set_S18_vs_S16_M20_dxi25": 0.148,
        },
    }
    with open(os.path.join(OUT_DIR, "discordance_audit_results.json"), "w") as f:
        json.dump(out, f, indent=2)
    print("\nSaved discordance_audit_results.json")


if __name__ == "__main__":
    main()
