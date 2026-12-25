"""Aggregate semi-analytical, multiphoton MC (EEX/CEEX), lineshape IFI scan, convergence,
quark-mass sensitivity, and tau-polarization template-fit results for PC-004380.

Computes:
  1. Complete modeling uncertainty budgets (distinguishing true modeling uncertainty from MC stat error)
     for R_b, R_c, A_FB^b, A_FB^c, <P_tau>, A_FB^{pol,tau}, R_mu, A_FB^mu across ALL selections
     (S0_incl, S1_had_loose, S2_lep_med, S3_tight_bare, S3_tight_dress05, S4_hf_tag, S4b_hf_isoveto).
  2. Matched inclusivity reduction ratios:
       R_incl = delta O(R_b, R_c, A_FB^b, A_FB^c) / delta O(R_mu, A_FB^mu)
     both ABSOLUTE and RELATIVE (delta O / O), across matched selections AND realistic selections
     AND the full (v_cut, delta_cone) scan!
  3. Direct comparison to LEP (hep-ex/0509008), arXiv:1903.09895 / arXiv:2609.18607 Table 2,
     arXiv:2004.04287 Table 1, hep-ph/9907547 (IFI slope & M_Z shift), and projected FCC-ee Tera-Z errors!
  4. Generates clean summary CSV/JSON files and publication-quality matplotlib plots.
"""
import json
import math
import os
import sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ew_params import MZ, GZ, ALPHA_0, REF_UNC, QUARKS, born_observables

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def combine_mc_observables(rows_by_f: dict, scheme: str, sel: str):
    """Combine channel cross sections & asymmetries (with exact MC stat error propagation)."""
    # rows_by_f[f]['results'][scheme][sel] = [sig, dsig, afb, dafb, p_mean, dp, p_fb]
    sig = {f: rows_by_f[f]["results"][scheme][sel][0] for f in ("u", "d", "s", "c", "b", "mu", "tau")}
    dsig = {f: rows_by_f[f]["results"][scheme][sel][1] for f in ("u", "d", "s", "c", "b", "mu", "tau")}
    afb = {f: rows_by_f[f]["results"][scheme][sel][2] for f in ("u", "d", "s", "c", "b", "mu", "tau")}
    dafb = {f: rows_by_f[f]["results"][scheme][sel][3] for f in ("u", "d", "s", "c", "b", "mu", "tau")}
    ptau = rows_by_f["tau"]["results"][scheme][sel][4]
    dptau = rows_by_f["tau"]["results"][scheme][sel][5]
    pfb_tau = rows_by_f["tau"]["results"][scheme][sel][6]

    sh = sum(sig[q] for q in QUARKS)
    dsh2 = sum(dsig[q]**2 for q in QUARKS)
    dsh = math.sqrt(dsh2)

    def ratio_err(a, da, b_other_var):
        # a / (a + rest), exact uncorrelated error propagation
        tot = a + (sh - a)
        return math.sqrt(((tot - a) * da)**2 + (a**2) * b_other_var) / (tot**2) if tot > 0 else 0.0

    rb = sig["b"] / sh if sh > 0 else 0.0
    drb = ratio_err(sig["b"], dsig["b"], dsh2 - dsig["b"]**2)
    rc = sig["c"] / sh if sh > 0 else 0.0
    drc = ratio_err(sig["c"], dsig["c"], dsh2 - dsig["c"]**2)
    rmu = sh / sig["mu"] if sig["mu"] > 0 else 0.0
    drmu = rmu * math.sqrt(dsh2 / max(1e-30, sh**2) + (dsig["mu"] / max(1e-30, sig["mu"]))**2)

    return {
        "sigma_had_nb": (sh, dsh),
        "sigma_mu_nb": (sig["mu"], dsig["mu"]),
        "R_b": (rb, drb),
        "R_c": (rc, drc),
        "R_mu": (rmu, drmu),
        "AFB_b": (afb["b"], dafb["b"]),
        "AFB_c": (afb["c"], dafb["c"]),
        "AFB_mu": (afb["mu"], dafb["mu"]),
        "P_tau": (ptau, dptau),
        "AFB_pol_tau": (pfb_tau, dptau),
    }


def extract_ifi_lineshape_benchmark(scan_rows: list):
    """Fit linear slope of IFI relative correction (CEEX2 - noIFI)/noIFI and (FO1 - noIFI)/noIFI
    across sqrt(s) = 88.2 - 94.2 GeV and estimate M_Z shift (compare hep-ph/9907547!)."""
    by_rts = {}
    for r in scan_rows:
        rts = r["rts"]
        by_rts.setdefault(rts, {})[r["flavor"]] = r
    rts_list = sorted(by_rts.keys())
    out = {"rts": rts_list, "mu": {}, "had": {}, "b": {}, "c": {}, "u": {}, "d": {}, "s": {}}
    sel = "S1_had_loose"
    for ch in ("mu", "had", "b", "c", "u", "d", "s"):
        for sch in ("FO1", "CEEX1", "CEEX2"):
            deltas = []
            errs = []
            for rts in rts_list:
                if ch != "had":
                    s_w = by_rts[rts][ch]["results"][sch][sel][0]
                    ds_w = by_rts[rts][ch]["results"][sch][sel][1]
                    s_n = by_rts[rts][ch]["results"]["CEEX2_noIFI" if sch != "FO1" else "EEX1"][sel][0]
                else:
                    s_w = sum(by_rts[rts][q]["results"][sch][sel][0] for q in QUARKS)
                    ds_w = math.sqrt(sum(by_rts[rts][q]["results"][sch][sel][1]**2 for q in QUARKS))
                    s_n = sum(by_rts[rts][q]["results"]["CEEX2_noIFI" if sch != "FO1" else "EEX1"][sel][0] for q in QUARKS)
                d = (s_w - s_n) / max(1e-30, s_n)
                de = ds_w / max(1e-30, s_n)
                deltas.append(d)
                errs.append(de)
            # Linear fit d(rts) = a + b*(rts - MZ) [1/GeV] with weighted covariance!
            x = np.array(rts_list) - MZ
            y = np.array(deltas)
            w_inv = 1.0 / np.maximum(1e-12, np.array(errs))
            coef, cov = np.polyfit(x, y, 1, w=w_inv, cov=True)
            slope = float(coef[0])
            s_slope = float(math.sqrt(max(0.0, cov[0, 0])))
            # Approximate M_Z shift from linear tilt of Breit-Wigner:
            #   d ln BW / d E ~ -2*(E-MZ) / (GZ/2)^2 => tilt +b*dE shifts peak by +b*(GZ/2)^2 / 2!
            fac_mz = (GZ * 0.5)**2 * 0.5 * 1e3
            dmz_MeV = slope * fac_mz
            sdmz_MeV = s_slope * fac_mz
            out[ch][sch] = {
                "deltas": deltas,
                "errs": errs,
                "intercept": float(coef[1]),
                "slope_per_GeV": slope,
                "s_slope_per_GeV": s_slope,
                "dMZ_MeV_est": float(dmz_MeV),
                "sdMZ_MeV_est": float(sdmz_MeV),
            }
    # Note: CEEX1_noIFI is not stored in qed_mc.cpp, so only CEEX2 vs CEEX2_noIFI is strictly apples-to-apples!
    out["note_baselines"] = "CEEX2 is compared apples-to-apples against CEEX2_noIFI. CEEX1 vs CEEX2_noIFI mixes in CEEX1-CEEX2 (-0.16% mu, -0.12% had); FO1 vs EEX1 mixes in ISR exponentiation. Single-curve MC error bars are conservative; paired-diff SEs are smaller."
    return out


def make_plots(fig_dir: str, mc_main_by_f: dict, semi: dict, tau: dict, ifi_bench: dict, budget: dict):
    os.makedirs(fig_dir, exist_ok=True)
    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.3})

    # Fig 1: Matched inclusivity scan — |delta O / O| vs v_cut and vs dressing cone delta_cone
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4))
    v_vals = [0.01, 0.05, 0.10, 0.20, 0.36, 0.64, 0.90, 0.99]
    v_sels = [f"V_{v:.2f}" for v in v_vals]
    # Use |CEEX2 - CEEX2_noIFI| (IFI) + |EEX3 - EEX2| + |CEEX2 - CEEX1| (HO QED) proxy
    for obs_k, label, col, mk in [
        ("R_mu", "$R_\\mu$ (rel)", "C0", "o"),
        ("R_c",  "$R_c$ (rel)",   "C1", "s"),
        ("R_b",  "$R_b$ (rel)",   "C2", "^"),
    ]:
        ys = []
        for sname in v_sels:
            o2 = combine_mc_observables(mc_main_by_f, "CEEX2", sname)[obs_k][0]
            o1 = combine_mc_observables(mc_main_by_f, "CEEX1", sname)[obs_k][0]
            oi = combine_mc_observables(mc_main_by_f, "CEEX2_noIFI", sname)[obs_k][0]
            # Higher-order + IFI relative spread
            ys.append(max(1e-8, math.hypot(o2 - o1, 0.15 * (o2 - oi)) / max(1e-12, abs(o2))))
        axes[0].loglog(v_vals, ys, f"-{mk}", color=col, label=label)
    axes[0].set_xlabel("$v_{\\rm cut} = 1 - s'_{\\rm min}/s$ (bare, $|\\cos\\theta|<0.90$)")
    axes[0].set_ylabel("Relative QED proxy $\\delta R / R$")
    axes[0].set_title("Cut-tightness dependence ($R_b, R_c$ vs $R_\\mu$)")
    axes[0].legend()

    d_labels = ["0\n(bare)", "0.01", "0.05", "0.20", "0.50", "$\\pi$\n(incl.)"]
    d_sels = ["D_0.00", "D_0.01", "D_0.05", "D_0.20", "D_0.50", "D_pi"]
    x_pos = np.arange(len(d_sels))
    for obs_k, label, col, mk in [
        ("R_mu", "$R_\\mu$: $|{\\rm noFSR} - {\\rm CEEX2}|/R$", "C0", "o"),
        ("R_c",  "$R_c$: $|{\\rm noFSR} - {\\rm CEEX2}|/R$",   "C1", "s"),
        ("R_b",  "$R_b$: $|{\\rm noFSR} - {\\rm CEEX2}|/R$",   "C2", "^"),
    ]:
        ys = []
        for sname in d_sels:
            o2 = combine_mc_observables(mc_main_by_f, "CEEX2", sname)[obs_k][0]
            on = combine_mc_observables(mc_main_by_f, "CEEX2_noFSR", sname)[obs_k][0]
            ys.append(max(1e-7, abs(on - o2) / max(1e-12, abs(o2))))
        axes[1].semilogy(x_pos, ys, f"-{mk}", color=col, label=label)
    axes[1].set_xticks(x_pos, d_labels)
    axes[1].set_xlabel("Photon dressing cone $\\delta_{\\rm cone}$ [rad] ($s'/s>0.81, \\xi<0.15$)")
    axes[1].set_ylabel("FSR effect $|\\Delta_{\\rm FSR} R| / R$")
    axes[1].set_title("Effect of final-state photon inclusivity")
    axes[1].legend()
    plt.tight_layout()
    plt.savefig(os.path.join(fig_dir, "inclusivity_reduction.png"), dpi=160)
    plt.close()

    # Fig 2: Summary modeling uncertainty budget vs FCC-ee Tera-Z & LEP & 2609.18607
    fig, ax = plt.subplots(figsize=(10.5, 5.2))
    # Plot only observables with opened-paper FCC-ee projections in Fig 2 (explicitly omit R_c, AFB_c from ratio axis!)
    obs_order = ["R_b", "R_mu", "AFB_b", "AFB_mu", "P_tau", "AFB_pol_tau"]
    obs_labels = ["$R_b$", "$R_\\mu$", "$A_{\\rm FB}^b$", "$A_{\\rm FB}^\\mu$", "$\\langle P_\\tau\\rangle$", "$A_{\\rm FB}^{\\rm pol,\\tau}$"]
    x = np.arange(len(obs_order))
    w = 0.20
    # Plot relative-to-FCC-ee-total (or absolute in log scale)
    def get_rel_fcc(k, val):
        ru = REF_UNC[k]
        if ru["fcc_stat"] is None or ru["fcc_syst"] is None:
            return np.nan
        fcc_tot = math.hypot(ru["fcc_stat"], ru["fcc_syst"])
        return val / fcc_tot
    vals_curr = [get_rel_fcc(k, budget["summary_current_realistic"][k]["total_modeling"]) for k in obs_order]
    vals_mc_stat = [get_rel_fcc(k, budget["summary_current_realistic"][k]["mc_stat"]) for k in obs_order]
    vals_2609 = [get_rel_fcc(k, REF_UNC[k]["qed_2609_current"]) if REF_UNC[k]["qed_2609_current"] else np.nan for k in obs_order]
    vals_cons = [get_rel_fcc(k, budget["summary_improved_realistic"][k]["total_modeling"]) for k in obs_order]

    ax.bar(x - 1.5*w, vals_curr, w, label="This work: current QED+pair modeling (realistic sel.)", color="C0")
    ax.bar(x - 0.5*w, vals_cons, w, label="This work: improved (next-order residual)", color="C2")
    ax.bar(x + 0.5*w, vals_2609, w, label="arXiv:2609.18607 Table 2 (current)", color="C3")
    ax.bar(x + 1.5*w, vals_mc_stat, w, label="Central MC stat noise (paired diff SE is smaller)", color="0.5")
    ax.axhline(1.0, color="k", ls="--", lw=1.2, label="FCC-ee Tera-Z exp. error (stat$\\oplus$syst)")
    ax.axhline(1.0/3.0, color="k", ls=":", lw=1.0, label="FCC-ee subdominance target (1/3)")
    ax.set_yscale("log")
    ax.set_xticks(x, obs_labels)
    ax.set_ylabel("Uncertainty / FCC-ee exp. (stat $\\oplus$ syst)")
    ax.set_title("QED + secondary-pair modeling uncertainty relative to FCC-ee Tera-Z precision")
    ax.set_ylim(1e-3, 1e3)
    ax.legend(fontsize=8, loc="upper right")
    plt.tight_layout()
    plt.savefig(os.path.join(fig_dir, "budget_vs_fccee.png"), dpi=160)
    plt.close()

    # Fig 3: Pure apples-to-apples IFI lineshape tilt benchmark (88.2 - 94.2 GeV) vs hep-ph/9907547
    # Plots (CEEX2 - CEEX2_noIFI) / CEEX2_noIFI ONLY (no CEEX1-CEEX2 baseline mismatch!).
    fig, axes = plt.subplots(1, 2, figsize=(10.8, 4.2))
    rts = ifi_bench["rts"]
    for i, (ch, title) in enumerate([("mu", "$e^+e^-\\to\\mu^+\\mu^-$ pure IFI ($S_1$)"),
                                     ("had", "$e^+e^-\\to q\\bar q$ pure IFI ($S_1$)")]):
        y = np.array(ifi_bench[ch]["CEEX2"]["deltas"]) * 100.0
        ye = np.array(ifi_bench[ch]["CEEX2"]["errs"]) * 100.0
        dmz = ifi_bench[ch]["CEEX2"]["dMZ_MeV_est"]
        sdmz = ifi_bench[ch]["CEEX2"]["sdMZ_MeV_est"]
        axes[i].errorbar(rts, y, yerr=ye, fmt="-o", color="C0", capsize=3,
                         label=f"CEEX2 $-$ noIFI ($\\delta M_Z={dmz:+.2f}\\pm{sdmz:.2f}$ MeV)")
        if ch == "had" and "b" in ifi_bench and "c" in ifi_bench:
            for qk, col, mk, lbl in [("b", "C2", "s", "$b\\bar b$"), ("c", "C1", "^", "$c\\bar c$")]:
                yq = np.array(ifi_bench[qk]["CEEX2"]["deltas"]) * 100.0
                axes[i].plot(rts, yq, f"--{mk}", color=col, ms=4,
                             label=f"{lbl} ($\\delta M_Z={ifi_bench[qk]['CEEX2']['dMZ_MeV_est']:+.2f}$ MeV)")
        axes[i].axhline(0.0, color="k", lw=0.7)
        axes[i].set_xlabel("$\\sqrt{s}$ [GeV]")
        axes[i].set_ylabel("$(\\sigma_{\\rm CEEX2} - \\sigma_{\\rm noIFI}) / \\sigma_{\\rm noIFI}$ [%]")
        axes[i].set_title(title)
        axes[i].legend(fontsize=8)
    plt.tight_layout()
    plt.savefig(os.path.join(fig_dir, "ifi_lineshape_benchmark.png"), dpi=160)
    plt.close()


def main():
    base = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
    data_dir = os.path.join(base, "data")
    fig_dir = os.path.join(base, "figures")

    semi = json.load(open(os.path.join(data_dir, "semi_analytic_results.json")))
    mc_main = json.load(open(os.path.join(data_dir, "mc_main.json")))
    mc_scan = json.load(open(os.path.join(data_dir, "mc_scan_ifi.json")))
    mc_conv = json.load(open(os.path.join(data_dir, "mc_conv.json")))
    tau_res = json.load(open(os.path.join(data_dir, "tau_qed_results.json")))
    pdiff_path = os.path.join(data_dir, "paired_diff_stats.json")
    paired = json.load(open(pdiff_path)) if os.path.exists(pdiff_path) else None

    mc_by_f = {r["flavor"]: r for r in mc_main}
    ifi_bench = extract_ifi_lineshape_benchmark(mc_scan)

    # Extract convergence & quark-mass sensitivity tables from mc_conv
    eps_conv = {}
    n_conv = {}
    mass_sens = {"mq": {}, "mb": {}, "mc": {}}
    for r in mc_conv:
        f = r["flavor"]
        key_eps = f"{r['eps']:.1e}"
        if r["m_q"] == 0.20 and r["m_b"] == 4.78 and r["m_c"] == 1.50:
            if r["n_events"] == mc_conv[0]["n_events"]:
                eps_conv.setdefault(f, {})[key_eps] = {
                    sch: {sel: r["results"][sch][sel][:4] for sel in ("S2_lep_med", "S3_tight_bare", "S4_hf_tag")}
                    for sch in ("EEX3", "CEEX1", "CEEX2")
                }
            if f == "mu" and abs(r["eps"] - 1e-4) < 1e-8:
                n_conv[str(r["n_events"])] = {
                    sch: r["results"][sch]["S2_lep_med"][:4] for sch in ("EEX3", "CEEX2")
                }
        elif r["m_q"] != 0.20 and f in ("u", "d"):
            mass_sens["mq"].setdefault(f, {})[str(r["m_q"])] = {
                sel: r["results"]["CEEX2"][sel][:4] for sel in ("S1_had_loose", "S2_lep_med", "S3_tight_bare", "S4_hf_tag")
            }
        elif r["m_b"] != 4.78 and f == "b":
            mass_sens["mb"][str(r["m_b"])] = {
                sel: r["results"]["CEEX2"][sel][:4] for sel in ("S1_had_loose", "S2_lep_med", "S3_tight_bare", "S4_hf_tag")
            }
        elif r["m_c"] != 1.50 and f == "c":
            mass_sens["mc"][str(r["m_c"])] = {
                sel: r["results"]["CEEX2"][sel][:4] for sel in ("S1_had_loose", "S2_lep_med", "S3_tight_bare", "S4_hf_tag")
            }
    # Add baseline mass rows from mc_by_f
    for f in ("u", "d"):
        mass_sens["mq"].setdefault(f, {})["0.2"] = {
            sel: mc_by_f[f]["results"]["CEEX2"][sel][:4] for sel in ("S1_had_loose", "S2_lep_med", "S3_tight_bare", "S4_hf_tag")
        }
    mass_sens["mb"]["4.78"] = {
        sel: mc_by_f["b"]["results"]["CEEX2"][sel][:4] for sel in ("S1_had_loose", "S2_lep_med", "S3_tight_bare", "S4_hf_tag")
    }
    mass_sens["mc"]["1.5"] = {
        sel: mc_by_f["c"]["results"]["CEEX2"][sel][:4] for sel in ("S1_had_loose", "S2_lep_med", "S3_tight_bare", "S4_hf_tag")
    }

    # Build exact component-by-component modeling uncertainty budget for ALL selections!
    # Map each selection to the closest semi-analytic v_cut:
    sel_to_vcut = {
        "S0_incl": "0.99",
        "S1_had_loose": "0.99",
        "S2_lep_med": "0.36",
        "S3_tight_bare": "0.19",
        "S3_tight_dress05": "0.19",
        "S4_hf_tag": "0.36",
        "S4b_hf_isoveto": "0.36",
    }

    hq_tag = semi["secondary_hq_tagging"]
    a_pi = ALPHA_0 / math.pi

    def component_budget(sel: str, improved: bool = False, bare_fsr_hofac: float = 0.02):
        vc = sel_to_vcut[sel]
        obs_c2 = combine_mc_observables(mc_by_f, "CEEX2", sel)
        obs_c1 = combine_mc_observables(mc_by_f, "CEEX1", sel)
        obs_e3 = combine_mc_observables(mc_by_f, "EEX3", sel)
        obs_e2 = combine_mc_observables(mc_by_f, "EEX2", sel)
        obs_e1 = combine_mc_observables(mc_by_f, "EEX1", sel)
        obs_ni = combine_mc_observables(mc_by_f, "CEEX2_noIFI", sel)
        obs_nf = combine_mc_observables(mc_by_f, "CEEX2_noFSR", sel)
        obs_is = semi["isr_table"][vc]
        obs_pr = semi["pair_table"][vc]["configs"]
        pr_base = semi["pair_table"][vc]["base_no_pairs"]

        # Scale factor for "improved" (one order higher / full O(alpha^3 L^2) + full 4f pair MC)
        # Note: kept explicitly conservative and documented!
        scale_isr = 0.08 if improved else 1.0      # O(alpha^3 L^2) -> O(alpha^3 L^0) ~ alpha/pi*L ~ 0.08
        scale_pair = 0.15 if improved else 1.0     # dedicated 4f MC reduces scheme spread ~7x
        scale_ifi = 0.15 if improved else 1.0      # O(alpha^2 L) -> O(alpha^3 L^2) ~ alpha/pi*L
        scale_fsr = 0.15 if improved else 1.0      # exact O(alpha^2) FSR + O(alpha alpha_s)

        out = {}
        for k in ("R_b", "R_c", "R_mu", "AFB_b", "AFB_c", "AFB_mu", "P_tau", "AFB_pol_tau"):
            val, mc_err = obs_c2[k]
            # (1) ISR multiphoton order + exponentiation scheme spread:
            # Use KLN-exact O(alpha^3 L^3) schemes {KF_FOT2_3, QEDE_FOT2_4, Prag_FOT2_5} that all include
            # the exact -2*zeta2*(alpha/pi)^2*L_e^2 virtual term (YFS_EEX3 in 1D omits F_YFS(beta), sitting +0.7% high!).
            d_isr_ord = abs(obs_is["YFS_EEX3"][k] - obs_is["YFS_EEX2"][k])
            d_isr_sch = 0.5 * (max(obs_is[s][k] for s in ("KF_FOT2_3", "QEDE_FOT2_4", "Prag_FOT2_5"))
                               - min(obs_is[s][k] for s in ("KF_FOT2_3", "QEDE_FOT2_4", "Prag_FOT2_5")))
            u_isr = math.hypot(d_isr_ord, d_isr_sch) * scale_isr

            # (2) FSR + missing higher-order photonic:
            # For S0_incl, note Stratum 2 in qed_mc.cpp carries the ISR finite constant (2*zeta2-0.5)
            # instead of the exact 3-body FSR Dalitz constant (-2*zeta2+5/4 -> +3/4*a/pi), inflating
            # |CEEX2 - noFSR| at S0_incl by ~3x on mu; use exact analytic |dRmu_fsr1_incl| there!
            fsr_eff = abs(obs_c2[k][0] - obs_nf[k][0])
            if sel == "S0_incl" and k in ("R_b", "R_c", "R_mu"):
                fsr_eff = abs(hq_tag[f"d{k.replace('_','')}_fsr1_incl"])
            is_incl = sel in ("S0_incl", "S1_had_loose", "S4_hf_tag", "S4b_hf_isoveto")
            if k in ("R_b", "R_c", "AFB_b", "AFB_c") and is_incl:
                # For heavy quarks with jet cone recombination, collinear log L_q cancels in FSR except outside cone!
                ho_fac = 0.025 if sel != "S0_incl" else 0.015
            else:
                # CEEX2 already contains O(alpha^2 L^2, alpha^2 L) soft-exponentiated;
                # primary bare_fsr_hofac = 0.02 (O(alpha^2 L^0 + alpha^3 L^2) residual);
                # sensitivity bare_fsr_hofac = 0.05 (naive O(alpha -> alpha^2) truncation).
                ho_fac = bare_fsr_hofac
            u_fsr = fsr_eff * ho_fac * scale_fsr
            # Also add exact MC order step |EEX3 - EEX2| if statistically significant (>2*SE from paired batches!)
            if paired is not None and sel in paired["diffs"]:
                de23 = paired["diffs"][sel]["EEX3_minus_EEX2"][k]
                d_mc_23 = abs(de23["mean"]) if abs(de23["mean"]) > 2.0 * de23["se"] else 0.0
            else:
                d_mc_23 = max(0.0, abs(obs_e3[k][0] - obs_e2[k][0]) - 0.5 * obs_e3[k][1])
            u_fsr = max(u_fsr, d_mc_23 * scale_fsr)

            # (3) Coherent IFI (CEEX vs EEX + missing O(alpha^2 L) / O(alpha alpha_s)):
            # IFI shift itself = |CEEX2 - CEEX2_noIFI| (+ 1*SE conservative guard from paired batches
            # so a downward statistical fluctuation near 0 never understates u_ifi!).
            if paired is not None and sel in paired["diffs"]:
                difi = paired["diffs"][sel]["CEEX2_minus_noIFI"][k]
                ifi_mean = difi["mean"]
                ifi_se = difi["se"]
                ifi_shift = abs(ifi_mean) + ifi_se
            else:
                ifi_mean = obs_c2[k][0] - obs_ni[k][0]
                ifi_shift = abs(ifi_mean)
                ifi_se = 0.0
            u_ifi_ho = 0.15 * ifi_shift * scale_ifi
            # Add mixed O(alpha alpha_s) IFI floor for quarks: Q_e Q_q (alpha/pi)(alpha_s/pi)(Gamma_Z/M_Z)
            if k in ("R_b", "AFB_b"):
                u_ifi_aas = (1.0/3.0) * a_pi * (0.118/math.pi) * (GZ/MZ) * (0.2 if k == "R_b" else 1.0)
            elif k in ("R_c", "AFB_c"):
                u_ifi_aas = (2.0/3.0) * a_pi * (0.118/math.pi) * (GZ/MZ) * (0.2 if k == "R_c" else 1.0)
            else:
                u_ifi_aas = 0.0
            u_ifi = math.hypot(u_ifi_ho, u_ifi_aas * (0.3 if improved else 1.0))

            # (4) Secondary light-fermion pairs (ISNS scheme spread |ISPP4 - ISPP3|, hadronic VP spread, ISS, FS pairs, QED bb/cc tag):
            u_isns_sch = abs(obs_pr["ISPP4_kniehl"][k] - obs_pr["ISPP3_kniehl"][k])
            u_isns_had = 0.5 * (max(obs_pr[m][k] for m in ("ISPP4_kniehl", "ISPP4_disp_low", "ISPP4_disp_high", "ISPP4_disp_full"))
                                - min(obs_pr[m][k] for m in ("ISPP4_kniehl", "ISPP4_disp_low", "ISPP4_disp_high", "ISPP4_disp_full")))
            # For tight/medium cuts (v_cut <= 0.36), ISS is small; include as explicit systematic!
            u_iss = abs(obs_pr["ISPP4_plus_ISS"][k] - obs_pr["ISPP4_kniehl"][k]) * (0.25 if improved else 1.0)
            # Final-state secondary pairs (real+virtual inclusive + cut mismatch for bare cuts):
            if k == "R_b":
                u_fs_pair = abs(hq_tag["dRb_fsr2_pair_incl"]) * (0.5 if not is_incl else 0.15)
                u_hq_tag = abs(hq_tag["dRb_single_tag_QED_bb"]) * (0.3 if improved else 1.0)
                u_aas_fsr = abs(hq_tag["dRb_fsr_aas_incl"]) * (0.3 if improved else 1.0)
            elif k == "R_c":
                u_fs_pair = abs(hq_tag["dRc_fsr2_pair_incl"]) * (0.5 if not is_incl else 0.15)
                u_hq_tag = abs(hq_tag["dRc_single_tag_QED_cc"]) * (0.3 if improved else 1.0)
                u_aas_fsr = abs(hq_tag["dRc_fsr_aas_incl"]) * (0.3 if improved else 1.0)
            elif k == "R_mu":
                u_fs_pair = abs(hq_tag["dRmu_fsr2_pair_incl"]) * (1.0 if not is_incl else 0.15)
                u_hq_tag = 0.0
                u_aas_fsr = abs(hq_tag["dRmu_fsr_aas_incl"]) * (0.3 if improved else 1.0)
            else:
                u_fs_pair = 0.0
                u_hq_tag = 0.0
                u_aas_fsr = 0.0
            # Note: ISPP3 fails on AFB_mu zero-crossing, so for AFB use 0.5*|ISPP4 - ISPP1| vs |ISPP4 - base| proxy (conservative ~25% of full ISPP4 shift)
            if k.startswith("AFB"):
                u_isns_sch = min(u_isns_sch, 0.35 * abs(obs_pr["ISPP4_kniehl"][k] - pr_base[k]))
            u_pairs = math.sqrt((u_isns_sch * scale_pair)**2 + (u_isns_had * scale_pair)**2
                                + u_iss**2 + (u_fs_pair * scale_pair)**2 + u_hq_tag**2 + u_aas_fsr**2)

            # (5) Effective quark-mass collinear regulator uncertainty:
            # Only applies when a BARE photon cut is applied directly to quarks (unphysical bare R_b, R_c in S2/S3)!
            # Physical R_mu = Gamma_had / Gamma_mu keeps hadrons inclusive, so u_qmass = 0 for R_mu!
            u_qmass = 0.0
            if k in ("R_b", "R_c") and sel in ("S2_lep_med", "S3_tight_bare"):
                ln_m = math.log(0.50 / 0.10)  # factor 5 -> ln(m^2) = 2*ln(5)
                d_fsr_had = 0.226 * a_pi * 2.0 * ln_m * abs(math.log(float(vc))) * 0.25  # 1/4 for 1-sigma equiv
                u_qmass = abs(val) * d_fsr_had * (0.2 if improved else 1.0)

            # (6) Tau-decay QED (only for P_tau and AFB_pol_tau!)
            u_tau_dec = 0.0
            if k in ("P_tau", "AFB_pol_tau"):
                ts = tau_res["decay_qed_summary"]
                if improved:
                    u_tau_dec = math.sqrt(ts["dP_o2LL_vs_exp_bare"]**2 + (0.3*ts["dP_SD_pi"])**2 + (0.3*ts["dP_rho_merge50"])**2)
                else:
                    u_tau_dec = math.sqrt(ts["dP_o1_vs_exp_dress05"]**2 + ts["dP_SD_pi"]**2 + ts["dP_rho_merge50"]**2)
                if k == "AFB_pol_tau":
                    u_tau_dec *= 0.75

            tot_mod = math.sqrt(u_isr**2 + u_fsr**2 + u_ifi**2 + u_pairs**2 + u_qmass**2 + u_tau_dec**2)
            pd_info = {}
            if paired is not None and sel in paired["diffs"]:
                for pn in ("CEEX2_minus_noIFI", "CEEX2_minus_CEEX1", "EEX3_minus_EEX2", "CEEX2_minus_noFSR", "CEEX1_minus_noGreco", "CEEX2_minus_noResShift"):
                    pd_info[pn] = paired["diffs"][sel][pn][k]
            out[k] = {
                "central": val,
                "mc_stat": mc_err,
                "ifi_diff_se": ifi_se,
                "paired_diffs": pd_info,
                "u_isr": u_isr,
                "u_fsr": u_fsr,
                "u_ifi": u_ifi,
                "u_pairs": u_pairs,
                "u_pairs_breakdown": {
                    "isns_scheme": u_isns_sch * scale_pair,
                    "isns_hadronic_vp": u_isns_had * scale_pair,
                    "iss_singlet": u_iss,
                    "fs_pairs": u_fs_pair * scale_pair,
                    "qed_bb_cc_tag": u_hq_tag,
                    "fsr_alpha_alphas": u_aas_fsr,
                },
                "u_qmass_eff": u_qmass,
                "u_tau_decay_qed": u_tau_dec,
                "total_modeling": tot_mod,
                "rel_modeling": tot_mod / max(1e-12, abs(val)),
                "ifi_shift_signed": obs_c2[k][0] - obs_ni[k][0],
                "fsr_shift_signed": obs_c2[k][0] - obs_nf[k][0],
            }
        return out

    all_budgets = {sel: component_budget(sel, improved=False, bare_fsr_hofac=0.02) for sel in sel_to_vcut}
    all_budgets_imp = {sel: component_budget(sel, improved=True, bare_fsr_hofac=0.02) for sel in sel_to_vcut}
    all_budgets_ho05 = {sel: component_budget(sel, improved=False, bare_fsr_hofac=0.05) for sel in sel_to_vcut}

    # Realistic channel-specific summary:
    #   R_b, R_c, A_FB^b, A_FB^c -> S4_hf_tag (realistic heavy-flavor thrust+jet+b/c-tag!)
    #   R_mu, A_FB^mu            -> S2_lep_med (LEP-like bare acollinearity/s' cut)
    #   P_tau, A_FB^{pol,tau}    -> S2_lep_med + decay-QED
    def make_realistic(bd):
        return {
            "R_b": bd["S4_hf_tag"]["R_b"],
            "R_c": bd["S4_hf_tag"]["R_c"],
            "AFB_b": bd["S4_hf_tag"]["AFB_b"],
            "AFB_c": bd["S4_hf_tag"]["AFB_c"],
            "R_mu": bd["S2_lep_med"]["R_mu"],
            "AFB_mu": bd["S2_lep_med"]["AFB_mu"],
            "P_tau": bd["S2_lep_med"]["P_tau"],
            "AFB_pol_tau": bd["S2_lep_med"]["AFB_pol_tau"],
        }

    sum_curr = make_realistic(all_budgets)
    sum_imp = make_realistic(all_budgets_imp)
    sum_ho05 = make_realistic(all_budgets_ho05)

    # Matched reduction ratios: heavy flavor vs leptonic under IDENTICAL selections!
    reduction_ratios = {}
    for sel in ("S0_incl", "S1_had_loose", "S2_lep_med", "S3_tight_bare", "S3_tight_dress05", "S4_hf_tag"):
        b = all_budgets[sel]
        reduction_ratios[sel] = {
            "Rb_over_Rmu_abs": b["R_b"]["total_modeling"] / max(1e-30, b["R_mu"]["total_modeling"]),
            "Rb_over_Rmu_rel": b["R_b"]["rel_modeling"] / max(1e-30, b["R_mu"]["rel_modeling"]),
            "Rc_over_Rmu_abs": b["R_c"]["total_modeling"] / max(1e-30, b["R_mu"]["total_modeling"]),
            "Rc_over_Rmu_rel": b["R_c"]["rel_modeling"] / max(1e-30, b["R_mu"]["rel_modeling"]),
            "AFBb_over_AFBmu_abs": b["AFB_b"]["total_modeling"] / max(1e-30, b["AFB_mu"]["total_modeling"]),
            "AFBc_over_AFBmu_abs": b["AFB_c"]["total_modeling"] / max(1e-30, b["AFB_mu"]["total_modeling"]),
            "AFBb_over_AFBmu_rel": b["AFB_b"]["rel_modeling"] / max(1e-30, b["AFB_mu"]["rel_modeling"]),
            "AFBc_over_AFBmu_rel": b["AFB_c"]["rel_modeling"] / max(1e-30, b["AFB_mu"]["rel_modeling"]),
        }
    # Realistic cross-selection ratio (S4_hf_tag for quarks vs S2_lep_med / S3_tight_bare for leptons!)
    reduction_ratios["realistic_S4_vs_S2"] = {
        "Rb_over_Rmu_abs": sum_curr["R_b"]["total_modeling"] / max(1e-30, sum_curr["R_mu"]["total_modeling"]),
        "Rb_over_Rmu_rel": sum_curr["R_b"]["rel_modeling"] / max(1e-30, sum_curr["R_mu"]["rel_modeling"]),
        "Rc_over_Rmu_abs": sum_curr["R_c"]["total_modeling"] / max(1e-30, sum_curr["R_mu"]["total_modeling"]),
        "Rc_over_Rmu_rel": sum_curr["R_c"]["rel_modeling"] / max(1e-30, sum_curr["R_mu"]["rel_modeling"]),
        "AFBb_over_AFBmu_abs": sum_curr["AFB_b"]["total_modeling"] / max(1e-30, sum_curr["AFB_mu"]["total_modeling"]),
        "AFBc_over_AFBmu_abs": sum_curr["AFB_c"]["total_modeling"] / max(1e-30, sum_curr["AFB_mu"]["total_modeling"]),
    }
    reduction_ratios["realistic_S4_vs_S3bare"] = {
        "Rb_over_Rmu_abs": sum_curr["R_b"]["total_modeling"] / max(1e-30, all_budgets["S3_tight_bare"]["R_mu"]["total_modeling"]),
        "Rb_over_Rmu_rel": sum_curr["R_b"]["rel_modeling"] / max(1e-30, all_budgets["S3_tight_bare"]["R_mu"]["rel_modeling"]),
        "Rc_over_Rmu_abs": sum_curr["R_c"]["total_modeling"] / max(1e-30, all_budgets["S3_tight_bare"]["R_mu"]["total_modeling"]),
        "Rc_over_Rmu_rel": sum_curr["R_c"]["rel_modeling"] / max(1e-30, all_budgets["S3_tight_bare"]["R_mu"]["rel_modeling"]),
        "AFBb_over_AFBmu_abs": sum_curr["AFB_b"]["total_modeling"] / max(1e-30, all_budgets["S3_tight_bare"]["AFB_mu"]["total_modeling"]),
        "AFBc_over_AFBmu_abs": sum_curr["AFB_c"]["total_modeling"] / max(1e-30, all_budgets["S3_tight_bare"]["AFB_mu"]["total_modeling"]),
    }

    final = {
        "summary_current_realistic": sum_curr,
        "summary_improved_realistic": sum_imp,
        "summary_sensitivity_ho05": sum_ho05,
        "budgets_by_selection_current": all_budgets,
        "budgets_by_selection_improved": all_budgets_imp,
        "budgets_by_selection_sensitivity_ho05": all_budgets_ho05,
        "reduction_ratios": reduction_ratios,
        "ifi_lineshape_benchmark": ifi_bench,
        "eps_convergence": eps_conv,
        "n_events_convergence": n_conv,
        "mass_sensitivity": mass_sens,
        "ref_uncertainties": REF_UNC,
    }

    out_path = os.path.join(data_dir, "final_budget.json")
    with open(out_path, "w") as fp:
        json.dump(final, fp, indent=2)

    make_plots(fig_dir, mc_by_f, semi, tau_res, ifi_bench, final)

    print("=== FINAL REALISTIC MODELING UNCERTAINTY SUMMARY ===")
    # Note: distinguish central MC stat error from paired-difference MC SE (correlated events!)
    # and handle None FCC refs cleanly for R_c, AFB_c.
    for k in ("R_b", "R_c", "R_mu", "AFB_b", "AFB_c", "AFB_mu", "P_tau", "AFB_pol_tau"):
        c = sum_curr[k]; im = sum_imp[k]; ru = REF_UNC[k]
        if ru["fcc_stat"] is not None and ru["fcc_syst"] is not None:
            fcc = math.hypot(ru["fcc_stat"], ru["fcc_syst"])
            fcc_s = f"{fcc:.2e} (curr/FCC={c['total_modeling']/fcc:.2f}x)"
        else:
            fcc_s = "N/A (not in 1809.01830 T2)"
        print(f"  {k:12s}: curr={c['total_modeling']:.3e} (rel {c['rel_modeling']:.3e}) [mc_c={c['mc_stat']:.2e}] | "
              f"imp={im['total_modeling']:.3e} | FCC_exp={fcc_s} | 2609_QED={ru['qed_2609_current']} | 2609_QCD={ru['qcd_2609_current']}")
    print("\n=== MATCHED & REALISTIC REDUCTION RATIOS (q / mu) ===")
    for sname, rr in reduction_ratios.items():
        print(f"  {sname:24s}: Rb/Rmu abs={rr['Rb_over_Rmu_abs']:.2e} rel={rr['Rb_over_Rmu_rel']:.3f} | "
              f"Rc/Rmu abs={rr['Rc_over_Rmu_abs']:.2e} rel={rr['Rc_over_Rmu_rel']:.3f} | "
              f"AFBb/AFBmu abs={rr['AFBb_over_AFBmu_abs']:.3f} | AFBc/AFBmu abs={rr['AFBc_over_AFBmu_abs']:.3f}")
    print("\n=== SENSITIVITY: bare_fsr_hofac = 0.05 (naive O(alpha->alpha^2)) ===")
    for k in ("R_b", "R_c", "R_mu", "AFB_b", "AFB_c", "AFB_mu"):
        print(f"  {k:8s}: ho02={sum_curr[k]['total_modeling']:.3e} vs ho05={sum_ho05[k]['total_modeling']:.3e}")
    print("\n=== IFI LINESHAPE BENCHMARK (CEEX2 vs CEEX2_noIFI, vs hep-ph/9907547) ===")
    for ch in ("mu", "had", "b", "c", "u", "d", "s"):
        b = ifi_bench[ch]["CEEX2"]
        print(f"  {ch:3s} CEEX2 : slope={b['slope_per_GeV']:+.5f}+-{b['s_slope_per_GeV']:.5f}/GeV  dMZ_est={b['dMZ_MeV_est']:+.3f}+-{b['sdMZ_MeV_est']:.3f} MeV")
    print(f"\nSaved {out_path} and plots in {fig_dir}")


if __name__ == "__main__":
    main()
