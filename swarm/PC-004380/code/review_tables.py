"""Rebuild the displayed review tables and result record from the JSON products.

Pass --check to compare without changing files. Run build_tables_and_budget.py
first. The surrounding interpretation is deliberately written separately.
"""
import argparse
import json
import math
from pathlib import Path
import re

from ifi_analysis import S4, V99, COMPARISONS, FLAVORS

ROOT = Path(__file__).resolve().parents[1]
LABELS = dict(zip(COMPARISONS, ["S0", "S1", "S2", "S3 bare", "S3 dressed", "S4",
                               "S4 vs S2", "S4 vs S3 bare"], strict=True))
NAMES = {
    "R_b": r"$R_b$", "R_c": r"$R_c$", "R_mu": r"$R_\mu$",
    "AFB_b": r"$A_{\rm FB}^b$", "AFB_c": r"$A_{\rm FB}^c$",
    "AFB_mu": r"$A_{\rm FB}^\mu$", "P_tau": r"$\langle P_\tau\rangle$",
    "AFB_pol_tau": r"$A_{\rm FB}^{{\rm pol},\tau}$",
}


def table(headings, rows):
    def line(row):
        assert len(row) == len(headings)
        return "| " + " | ".join(map(str, row)) + " |"
    return "\n".join([line(headings), line(["---"] + ["---:"]*(len(headings)-1))]
                     + [line(row) for row in rows])


def sci(x):
    return f"{x:.2e}".replace("e-0", "e−").replace("e+0", "e+") if x else "—"


def pair(d, se, digits=2):
    return f"{d*1e4:+.{digits}f} ± {se*1e4:.{digits}f}".replace("-", "−")


def show_d(x, digits=2):
    return pair(x["mean"], x["se"], digits)


def show_r(x):
    return f'{x["ratio"]:.3f} ± {x["mc_se"]:.3f}'


def percentile_summary(matched):
    bounds = [matched[f]["guarded"]["bootstrap_p025_p975"] for f in ("b", "c")]
    if all(hi < 1.0 for _, hi in bounds):
        return (f"Both S4 bootstrap 2.5th–97.5th percentile intervals "
                f"([{bounds[0][0]:.3f}, {bounds[0][1]:.3f}] for b and "
                f"[{bounds[1][0]:.3f}, {bounds[1][1]:.3f}] for c) lie well below one. ")
    if all(lo <= 1.0 <= hi for lo, hi in bounds):
        return "Both S4 bootstrap ranges (2.5th to 97.5th percentiles) include one. "
    return ""


def support_blocks(semi, tau):
    """Compute the pair and decay tables directly from the earlier integrations."""
    def signed(x, n=2):
        return f"{x:+.{n}e}".replace("e-0", "e-").replace("-", "−")
    names = ("R_b","R_c","R_mu","AFB_b","AFB_c","AFB_mu","P_tau")
    columns = [r"$\Delta " + NAMES[k][1:] for k in names]
    columns[-1] = r"$\Delta P_\tau$"
    rows = []
    for cut, variant in [("0.19","4"),("0.36","1"),("0.36","3"),("0.36","4"),
                         ("0.36","+"),("0.99","4"),("0.99","+")]:
        data = semi["pair_table"][cut]
        code = "ISPP4_plus_ISS" if variant=="+" else "ISPP"+variant+"_kniehl"
        label = "ISPP4 + ISS" if variant=="+" else "ISPP"+variant
        rows.append([cut, label, *[signed(data["configs"][code][k] - data["base_no_pairs"][k])
                                   for k in names]])
    pairs = table([r"$v_{\rm cut}$", "Pair model", *columns], rows)
    fs = semi["secondary_hq_tagging"]
    rows = []
    for label, field in [
        ("Inclusive first-order FSR","fsr1_incl"),
        ("Inclusive FS pairs, real + virtual","fsr2_pair_incl"),
        ("Mixed FSR term in the model","fsr_aas_incl"),
        ("Secondary heavy-flavor single tag","single_tag_QED_"),
        (r"Replacing $\alpha(0)$ by $\alpha(M_Z^2)$ in first-order FSR","alpha_run_shift")]:
        row = [label]
        for f in ("b","c","mu"):
            key = "dR"+f+"_"+field + (f*2 if field=="single_tag_QED_" else "")
            row.append(signed(fs[key],3) if key in fs else "—")
        rows.append(row)
    rates = table(["Variation", *columns[:3]], rows)
    ts = tau["decay_qed_summary"]
    decay = table(["Change",r"Contribution to $\langle P_\tau\rangle$ sensitivity"],
                  [[name,sci(ts["dP_"+term])] for name, term in [
                      ("First order vs exponentiated, bare, all four modes","o1_vs_exp_bare"),
                      ("Second-order leading log vs exponentiated, bare, all four","o2LL_vs_exp_bare"),
                      ("First order vs exponentiated, dressed leptonic modes","o1_vs_exp_dress05"),
                      ("Pion structure term, weighted half difference of the two signs","SD_pi"),
                      (r"Rho reconstruction, weighted 50% $\pi^0$–photon merging variation","rho_merge50")]])
    return {"pairshifts": pairs, "fsrates": rates, "decay": decay}


def summary_blocks(final, audit):
    nominal = audit["nominal"]
    comp = audit["comparisons"]
    matched = comp[S4]
    current = final["summary_current_realistic"]
    mu = nominal["mu"]["selections"]
    bs = nominal["b"]["selections"]
    cs = nominal["c"]["selections"]
    s4_mu = show_d(mu[S4]["CEEX2_minus_noIFI"])
    s4_b = show_d(bs[S4]["CEEX2_minus_noIFI"])
    s4_c = show_d(cs[S4]["CEEX2_minus_noIFI"])
    vr = show_d(mu[V99]["CEEX2_minus_noIFI"])
    rb, rc = [show_r(matched[f]["guarded"]) for f in ("b","c")]
    split = comp["realistic_S4_vs_S2"]
    tight = comp["S3_tight_bare"]
    umu = final["budgets_by_selection_current"][S4]["AFB_mu"]
    out = {}
    rr_s4 = final["reduction_ratios"][S4]
    out["rates_summary"] = (
        f"For jet and thrust cuts (S4) at the Z pole, the relative rate uncertainty ratios to the matched muon "
        f"width ratio are {rr_s4['Rb_over_Rmu_rel']:.3f} for b and {rr_s4['Rc_over_Rmu_rel']:.3f} for c. "
        f"The model gives u(R_b) = {sci(current['R_b']['total_modeling'])}, "
        f"u(R_c) = {sci(current['R_c']['total_modeling'])}, "
        f"u(⟨P_τ⟩) = {sci(current['P_tau']['total_modeling'])} and "
        f"u(A_FB^pol,τ) = {sci(current['AFB_pol_tau']['total_modeling'])}. "
        "The last two are dominated by heuristic hadronic-decay variations."
    )
    out["headline"] = (
        f"After fixing four interference bugs in the parton-level Monte Carlo, the matched **S4** "
        f"initial–final interference (IFI) shifts at $\\epsilon=10^{{-4}}$ are **({s4_mu}) × 10⁻⁴** (μ), "
        f"**({s4_b}) × 10⁻⁴** (b), and **({s4_c}) × 10⁻⁴** (c), restoring mass independence and "
        f"approximate $Q_e Q_f$ charge scaling. The revised matched S4 absolute asymmetry uncertainty "
        f"ratios to muons are **{rb} for b** and **{rc} for c**. "
        f"{percentile_summary(matched)}"
        f"Using S2 for muons and S4 for quarks gives {show_r(split['b']['guarded'])} (b) "
        f"and {show_r(split['c']['guarded'])} (c). Under matched S3 bare cuts the ratios are "
        f"{show_r(tight['b']['guarded'])} (b) and {show_r(tight['c']['guarded'])} (c).\n\n"
        f"The revised S4 asymmetry budgets for b, c and μ are {sci(current['AFB_b']['total_modeling'])}, "
        f"{sci(current['AFB_c']['total_modeling'])} and {sci(umu['total_modeling'])}. "
        f"The S2 muon budget is {sci(current['AFB_mu']['total_modeling'])}. "
        "All ± values here are numerical standard errors (SEs) conditional on the stated model, "
        "keeping the posted one-SE allowance in the IFI rule. Section 7 of [the solution](solution.md) "
        "also gives the matched result without that allowance."
    )
    out["scan"] = ("Muon shifts $\\Delta A_{\\rm FB}^{\\rm IFI}$ in units of $10^{-4}$ "
                   "with paired, stratified MC SEs from the corrected generator. Indices start at zero.\n\n"
                   + table(["Index / scan", "Seed", "Cutoff", "Events", "V_0.99", "S4"], [
                       [f"{v['index']} / {v['scan']}", v["seed"], f"{v['eps']:.0e}",
                        f"{v['n_events']:,}", pair(v[V99], v[V99+"_se"]), pair(v["S4"], v["S4_se"])]
                       for v in audit["conv_mu"]]))
    b8 = audit["batch8_fixed_mu"]
    replay = audit["replay"]["eight_batch_check"]
    out["oldcheck"] = (
        f"The largest absolute difference from the regenerated on/off asymmetries over "
        f"the 15 replays and both cuts is {sci(audit['replay']['max_abs_afb_difference_from_archive'])}. "
        f"At $\\epsilon=10^{{-4}}$ the eight regenerated iid production batches give "
        f"({show_d(b8[V99])}) × 10⁻⁴ at `V_0.99` and ({show_d(b8[S4])}) × 10⁻⁴ at S4 (batch SEs). "
        f"Replaying the same eight event sets gives paired event-based SEs of "
        f"{sci(replay[V99]['paired_iid_se'])} at `V_0.99` and {sci(replay[S4]['paired_iid_se'])} at S4. "
        f"The independent higher-statistics scrambled estimate at `V_0.99` is **({vr}) × 10⁻⁴** "
        "(much smaller than under tight cuts because photon-exchange radiative return scales with $Q_f^2$ "
        "and opposes the $Z$-peak interference, consistent with Eq. (34) of arXiv:1801.08611). "
        "No analytic agreement is claimed from single 400k draws."
    )
    mu_checks = [audit["other_runs"][k] for k in ("check_mu_eps3", "check_mu_small", "check_mu_eps5", "check_mu_eps6")
                 if k in audit["other_runs"]]
    q_checks = [audit["other_runs"][k] for k in ("check_b_eps3", "check_c_eps3") if k in audit["other_runs"]]
    if mu_checks:
        scans = []
        for record in mu_checks + q_checks:
            meta, cuts = record["metadata"], record["selections"]
            scans.append([meta["flavor"], f"{meta['eps']:.0e}", meta["batch_seeds"][0], meta["n_batches"],
                          f"{meta['n_points']:,}", show_d(cuts[V99]["CEEX2_minus_noIFI"]),
                          show_d(cuts[S4]["CEEX2_minus_noIFI"])])
        out["oldcheck"] += (
            "\n\n**Independent cutoff check.** These shorter scrambled integrations use the "
            "method of Section 3.4 with proposal counts 4,096 / 65,536 / 262,144 (μ) and "
            "4,096 / 131,072 / 262,144 (b, c) per batch. "
            "Shift columns are in units of $10^{-4}$ with between-batch SEs.\n\n"
            + table(["Flavor", "Cutoff", "First seed", "Batches", "Points", "V_0.99", "S4"], scans)
            + "\n\nFor b and c the shifts are stable between $\\epsilon=10^{-3}$ and $10^{-4}$ within SEs. "
            "For muons, a residual $\\sim 10^{-4}$ drift per decade of $\\epsilon$ remains because Stratum 2 "
            "uses an ISR-like collinear hard-FSR weight rather than the exact 3-body FSR Dalitz weight "
            "(Section 8). None of these diagnostic runs is averaged into the nominal $\\epsilon=10^{-4}$ results."
        )
        if "check_mu_eps6" in audit["other_runs"]:
            noisy = audit["other_runs"]["check_mu_eps6"]["selections"][V99]
            lo, hi = noisy["ifi_batch_min_max"]
            bounds = f"{lo*1e4:+.2f} to {hi*1e4:+.2f}".replace("-", "−")
            out["oldcheck"] += (
                f" At $\\epsilon=10^{{-6}}$, individual muon `V_0.99` batch shifts span {bounds} "
                "in units of $10^{-4}$ due to increased soft-stratum cancellation."
            )

    # New charge-scaling and mass-independence block!
    cs_rows = []
    cs_cuts = [("S0_incl", "S0 incl"), ("S2_lep_med", "S2 med"),
               ("S3_tight_bare", "S3 bare"), (S4, "S4 tag"), (V99, "V_0.99")]
    for key, lbl in cs_cuts:
        row = audit["charge_scaling"][key]
        def fmt_rat(entry):
            if entry is None:
                return "—"
            return f"{entry['ratio']:+.2f} ± {entry['se']:.2f}".replace("-", "−")
        cs_rows.append([lbl, show_d(row["mu"]), show_d(row["b"]), show_d(row["c"]),
                        fmt_rat(row["b_over_mu"]), fmt_rat(row["c_over_mu"]), fmt_rat(row["c_over_b"])])
    mi_rows = []
    for f, lbl_f in (("b", "b (4.78 → m_μ)"), ("c", "c (1.50 → m_μ)")):
        if f not in audit["mass_independence"]:
            continue
        mdata = audit["mass_independence"][f]["selections"]
        for key, lbl_c in cs_cuts:
            r = mdata[key]
            mi_rows.append([f"{lbl_f}, {lbl_c}", show_d(r["nominal"]), show_d(r["light_mass"]),
                            pair(r["diff_light_minus_nom"], r["se_diff"]),
                            f"{r['z_score']:+.2f}".replace("-", "−")])
    n_mi_pts = audit["other_runs"]["check_b_m_mu"]["metadata"]["n_points"] if "check_b_m_mu" in audit["other_runs"] else 0
    out["chargemass"] = (
        "**Charge scaling across selections.** Nominal $\\Delta A_{\\rm FB}^{\\rm IFI}$ shifts at "
        "$\\epsilon=10^{-4}$ in units of $10^{-4}$. At leading order (Eq. 35 of arXiv:1801.08611), "
        "$b/\\mu \\approx +1/3$, $c/\\mu \\approx -2/3$, and $c/b \\approx -2$.\n\n"
        + table(["Selection", "μ shift", "b shift", "c shift", "b / μ", "c / μ", "c / b"], cs_rows)
        + "\n\nUnder tight and medium cuts (`S2`, `S3 bare`, `S4`), $b$ and $c$ follow the "
        "$Q_e Q_f$ sign and magnitude scaling ($c/b \\approx -2$; $b/\\mu \\approx +0.30$ at recombined `S4`). "
        "Under `S2` and `S3 bare`, $|b/\\mu|$ ($0.22$–$0.23$) and $|c/\\mu|$ ($0.46$–$0.52$) lie modestly below "
        "$1/3$ and $2/3$: an independent $O(\\alpha)$ eikonal+Greco+box integral predicts $b/\\mu = +0.20$ and "
        "$c/\\mu = -0.49$ at $v_{\\rm cut} = 0.19$–$0.36$ because the non-logarithmic $\\gamma Z$ box residual "
        "carries opposite signs on $(LL,RR)$ vs $(LR,RL)$ channels (shifting with the electroweak coupling "
        "asymmetry $\\mathcal{A}_b=0.935, \\mathcal{A}_c=0.668$ vs $\\mathcal{A}_\\mu=0.147$), alongside stronger "
        "$Q_f^2$-weighted muon FSR near the $s'$ cut. "
        "Under loose cuts (`S0`, `V_0.99`), the muon shift is strongly reduced relative to tight cuts "
        "because $\\gamma$-exchange radiative return scales as $Q_f^2$ (nine times stronger for "
        "$\\mu$ than for $b$), consistent with Eq. (34) of arXiv:1801.08611.\n\n"
        "**Final-state mass independence test.** Lowering only the quark mass to $m_\\mu = 0.10566$ GeV "
        "in independent scrambled runs ([check_b_m_mu.json](data/ifi/check_b_m_mu.json) and "
        f"[check_c_m_mu.json](data/ifi/check_c_m_mu.json), {n_mi_pts:,} points each) shows no mass drift "
        "(shifts in $10^{-4}$):\n\n"
        + table(["Test / selection", "Nominal mass", "$m_q = m_\\mu$", "Light − Nominal", "$z$"], mi_rows)
        + "\n\n![Charge scaling and mass independence of corrected IFI shifts](figures/ifi_charge_and_mass.png)"
    )

    rows = []
    for f in FLAVORS:
        meta = nominal[f]["metadata"]
        rows.append([f, meta["n_batches"], *(f"{z:,}" for z in meta["counts"]),
                     f"{meta['n_points']:,}", meta["batch_seeds"][0]])
    out["sample"] = ("Proposed integration points per batch and totals, with consecutive "
                     "seeds starting as shown. Rejected proposals are included in the counts.\n\n"
                     + table(["Flavor", "Batches", "Zero", "One", "Multi", "Total points", "First seed"], rows))
    rows = []
    for f, sel in [("mu", S4), ("b", S4), ("c", S4), ("mu", V99)]:
        diag = nominal[f]["convergence"][sel]
        y = nominal[f]["selections"][sel]
        rows.append([f + (" S4" if sel == S4 else " V_0.99"),
                     *(show_d(diag[s]) for s in ("first_half","second_half","full")),
                     pair(y["ifi_shift_pooled"], y["ifi_se_pooled_jackknife"])])
    contrib = nominal["mu"]["S4_ifi_pooled_by_stratum"]
    contrib_b = nominal["b"]["S4_ifi_pooled_by_stratum"]
    contrib_c = nominal["c"]["S4_ifi_pooled_by_stratum"]
    pilot = audit["other_runs"]["check_mu_small"]
    meta = pilot["metadata"]
    sizes = ", ".join(f"{n:,}" for n in meta["counts"])
    def fmt_st(d):
        return ", ".join(f"{d[k]*1e4:+.2f}".replace("-", "−") for k in ("zero", "one", "multi"))
    out["stability"] = (
        "Paired IFI differences and SEs in units of $10^{-4}$. The halves are disjoint. "
        "The full and pooled columns reuse the same points.\n\n"
        + table(["Flavor / cut", "First half", "Second half", "Full batch mean", "Pooled"], rows)
        + "\n\nThe S4 result involves large cancellations between virtual/soft and real strata. "
        "Dividing each stratum’s signed sum by its **scheme’s full** total weight before differencing, "
        f"the zero-, one- and multiple-photon contributions to the pooled S4 shift (in $10^{{-4}}$) are: "
        f"μ ({fmt_st(contrib)}), b ({fmt_st(contrib_b)}), and c ({fmt_st(contrib_c)}).\n\n"
        f"A [smaller muon run](data/ifi/check_mu_small.json) at the same cutoff uses "
        f"{meta['n_batches']} independent batches starting at seed {meta['batch_seeds'][0]} "
        f"with stratum sizes {sizes} ({meta['n_points']:,} points overall). "
        f"It gives ({show_d(pilot['selections'][S4]['CEEX2_minus_noIFI'])}) × 10⁻⁴ at S4 "
        f"and ({show_d(pilot['selections'][V99]['CEEX2_minus_noIFI'])}) × 10⁻⁴ at `V_0.99`. "
        "It is kept separate from the estimates used below."
    )
    budgets = []
    for key, label in NAMES.items():
        b = current[key]
        cut = "S4" if key in ("R_b","R_c","AFB_b","AFB_c") else "S2"
        budgets.append([label+" "+cut, f"{b['central']:.6g}",
                        *(sci(b[k]) for k in ("u_isr","u_fsr","u_ifi","u_pairs","u_tau_decay_qed")),
                        "**"+sci(b["total_modeling"])+"**", sci(b["mc_stat"])])
    out["budget"] = table(["Observable", "Central", "ISR", "FSR", "IFI", "Pairs", "Decay",
                           "Total", "Central SE"], budgets)
    out["budget"] += "\n\nThe matched S4 comparison uses these inputs. The two shift columns "
    out["budget"] += "are in $10^{-4}$, while the two budget columns are in $10^{-5}$. "
    out["budget"] += "The last column includes the numerical SE from Section 6.2.\n\n"
    rows = []
    for f in FLAVORS:
        y = nominal[f]["selections"][S4]
        g = y["guarded"]
        rows.append([f, show_d(y["CEEX2_minus_noIFI"],3),
                     pair(y["fsr_shift_signed"], y["CEEX2_minus_noFSR"]["se"],3),
                     f"{g['u_ifi']*1e5:.3f}", f"{g['total']*1e5:.3f} ± {g['mc_se']*1e5:.3f}"])
    out["budget"] += table(["Flavor", "IFI shift", "no-FSR difference", "IFI budget", "Total budget"],rows)
    out["budget"] += ("\n\nThe no-FSR difference uses pooled sums. Its displayed SE is the "
                      "scatter-based SE of the paired batch differences.")
    ratios, rates = [], []
    for s, lbl in LABELS.items():
        a = comp[s]
        r = final["reduction_ratios"][s]
        ratios.append([lbl,
                       *(f"{a[f]['prior_round0']:.3f}" for f in ("b", "c")),
                       *(f"{a[f]['prior_round1']:.3f}" for f in ("b", "c")),
                       *(show_r(a[f]["guarded"]) for f in ("b", "c"))])
        rates.append([lbl, sci(r["Rb_over_Rmu_abs"]), f"{r['Rb_over_Rmu_rel']:.3f}",
                      sci(r["Rc_over_Rmu_abs"]), f"{r['Rc_over_Rmu_rel']:.3f}"])
    out["ratios"] = table(["Selection", "Orig. b", "Orig. c", "Prior rev. b", "Prior rev. c",
                           "Revised b ± SE", "Revised c ± SE"], ratios)
    out["rates"] = table(["Selection","b absolute","b relative","c absolute","c relative"], rates)
    b4, c4, m4 = (nominal[f]["selections"][S4] for f in ("b", "c", "mu"))
    def allowance(x):
        return x["se"] / (abs(x["mean"]) + x["se"])
    hist1 = audit["historical_reference"]["round1_before_ifi_fix"]
    def fmt_hist(vals):
        return f"{vals[0]:+.2f} ± {vals[1]:.2f}".replace("-", "−")
    out["precision"] = (
        f"In the revised S4 calculation, the one-SE numerical allowance $s_d$ accounts for "
        f"{allowance(m4['CEEX2_minus_noIFI']):.1%} of the muon photonic IFI term, "
        f"{allowance(b4['CEEX2_minus_noIFI']):.1%} for b, and "
        f"{allowance(c4['CEEX2_minus_noIFI']):.1%} for c.\n\n"
        f"Correcting the interference bugs reduces the S4 quark IFI shifts from "
        f"({fmt_hist(hist1['S4_IFI_1e4']['b'])}) × 10⁻⁴ (b) and "
        f"({fmt_hist(hist1['S4_IFI_1e4']['c'])}) × 10⁻⁴ (c) to "
        f"({show_d(b4['CEEX2_minus_noIFI'])}) × 10⁻⁴ and ({show_d(c4['CEEX2_minus_noIFI'])}) × 10⁻⁴, "
        f"respectively. Consequently, the S4 asymmetry budgets fall from {sci(hist1['u_AFB_b_S4'])} to "
        f"{sci(b4['guarded']['total'])} for b and from {sci(hist1['u_AFB_c_S4'])} to "
        f"{sci(c4['guarded']['total'])} for c (while μ moves from {sci(hist1['u_AFB_mu_S4'])} to "
        f"{sci(m4['guarded']['total'])}).\n\n"
        "The table below shows the numerical uncertainty and the effect of removing the one-SE allowance at matched S4.\n\n"
    )
    # Re-ensure clean ASCII hyphens only where needed (none in prose above except negative signs)
    rows = []
    for f in ("b","c"):
        g = matched[f]["guarded"]
        lo, hi = g["bootstrap_p025_p975"]
        rows.append([f, show_r(g), f"[{lo:.3f}, {hi:.3f}]", f"{g['jackknife_se']:.3f}",
                     show_r(matched[f]["without_guard"])])
    out["precision"] += table(["S4", "Posted rule, fixed IFI", "2.5–97.5 percentiles",
                               "Jackknife SE","Without allowance ± SE"], rows)
    out["precision"] += (
        f"\n\nResampling the muon batches alone gives ratio SEs of "
        f"{matched['b']['guarded']['mu_only_se']:.3f} for b and {matched['c']['guarded']['mu_only_se']:.3f} for c. "
        f"Resampling only the respective quark batches gives "
        f"{matched['b']['guarded']['quark_only_se']:.3f} and {matched['c']['guarded']['quark_only_se']:.3f}. "
        f"The bootstrap correlation between the two S4 ratios is "
        f"{matched['bc_corr_guarded']:+.2f}, owing to their common denominator."
        "\n\n![Numerical uncertainty of the revised asymmetry ratios across cuts]"
        "(figures/asymmetry_ratios.png)"
    )
    return out


def record(final, audit):
    match = audit["comparisons"][S4]
    mu = audit["nominal"]["mu"]["selections"]
    bs = audit["nominal"]["b"]["selections"]
    cs = audit["nominal"]["c"]["selections"]
    rb, rc = [show_r(match[f]["guarded"]) for f in ("b","c")]
    current = final["summary_current_realistic"]
    rr_s4 = final["reduction_ratios"][S4]
    orders = {}
    for k,v in current.items():
        pick = "S4" if k in ("R_b","R_c","AFB_b","AFB_c") else "S2"
        orders[k] = {"selection": pick, "u": v["total_modeling"]}
        if "total_mc_se" in v:
            orders[k]["numerical_se"] = v["total_mc_se"]
    y = mu[S4]["guarded"]
    orders["AFB_mu_matched_S4"] = {"selection": "S4", "u": y["total"], "numerical_se": y["mc_se"]}
    return {
        "problem_id": "PC-004380", "verdict": "partial",
        "claim": (
            "Illustrative Z-pole parton-level QED and secondary-pair sensitivity budgets after fixing "
            "four interference bugs (massive-fermion virtual/soft IR mismatch, multiphoton coherent "
            "partition sum and amplitude-level Greco factor, Stratum 0 quadratic box pole and missing "
            "massive helicity flips / Li2 early exit, and Stratum 1 MIS proposal density). "
            "The corrected IFI shifts are mass-independent and follow approximate Q_e Q_f scaling. "
            f"Matched S4 gives u(A_FB^b)/u(A_FB^mu) = {rb} and u(A_FB^c)/u(A_FB^mu) = {rc} "
            "(numerical SEs with the posted IFI allowance), with S4 budgets "
            f"u(A_FB^b)={orders['AFB_b']['u']:.2e}, u(A_FB^c)={orders['AFB_c']['u']:.2e}, "
            f"and u(A_FB^mu)={y['total']:.2e} (and u(A_FB^mu, S2)={orders['AFB_mu']['u']:.2e}). "
            f"All tested selections give heavy-flavor asymmetry ratios below one. "
            f"The S4 IFI shifts are ({show_d(mu[S4]['CEEX2_minus_noIFI'])}) x 10^-4 (mu), "
            f"({show_d(bs[S4]['CEEX2_minus_noIFI'])}) x 10^-4 (b), and "
            f"({show_d(cs[S4]['CEEX2_minus_noIFI'])}) x 10^-4 (c). "
            f"At S4 u(R_b)={orders['R_b']['u']:.2e}, u(R_c)={orders['R_c']['u']:.2e}, with relative "
            f"ratios to R_mu of {rr_s4['Rb_over_Rmu_rel']:.3f} and {rr_s4['Rc_over_Rmu_rel']:.3f}. "
            f"Tau sensitivities {orders['P_tau']['u']:.2e} and {orders['AFB_pol_tau']['u']:.2e} "
            "are dominated by heuristic hadronic decay variations."
        ),
        "modeling_budgets": orders,
        "S4_mu_IFI": mu[S4]["CEEX2_minus_noIFI"],
        "V_0.99_mu_IFI": mu[V99]["CEEX2_minus_noIFI"],
        "S4_IFI_by_flavor": {f: audit["nominal"][f]["selections"][S4]["CEEX2_minus_noIFI"] for f in FLAVORS},
        "V_0.99_IFI_by_flavor": {f: audit["nominal"][f]["selections"][V99]["CEEX2_minus_noIFI"] for f in FLAVORS},
        "mass_independence_S0_incl": {
            f: audit["mass_independence"][f]["selections"]["S0_incl"]
            for f in ("b", "c") if f in audit["mass_independence"]
        },
        "matched_S4_ratios": {f: {k: match[f][k] for k in ("guarded","without_guard")}
                              for f in ("b","c")},
        "asymmetry_ratios_by_selection": {
            s: {f: v[f]["guarded"]["ratio"] for f in ("b","c")}
            for s,v in audit["comparisons"].items()},
        "asymmetry_ratio_numerical_se_by_selection": {
            s: {f: v[f]["guarded"]["mc_se"] for f in ("b","c")}
            for s,v in audit["comparisons"].items()},
        "uncertainty_scope": (
            "The absolute budgets are scaled model variations in an additive extraction. "
            "The ratio error bars reflect numerical integration conditional on the corrected weights, "
            "epsilon=1e-4, cuts and fixed modeling prescriptions."
        ),
        "still_open": (
            "Detector-level pole extraction, shower and hadronization effects, exact two-photon "
            "and higher-order spin amplitudes, exact 3-body hard-FSR Dalitz weights in multiphoton "
            "strata, mixed QED-QCD, four-fermion angular migration, and calibrated tau decay effects."
        ),
        "closest_prior_result": (
            "The ESPPU working group, arXiv:2609.18607 Sec. 2.1.1 and Table 2, motivates "
            "the heavy-flavor inclusivity comparison and gives leptonic QED reference scales; "
            "Jadach and Yost, arXiv:1801.08611 Eq. (29, 34, 35), provides the CEEX IFI charge-scaling "
            "and semisoft+box benchmark."
        ),
        "searches": ["The supplied issue, review and archived data", "arXiv:1801.08611", "References in solution.md"],
        "verification": (
            "Unit self-tests (Ward, gauge, Born, soft-FSR, Li2, massive soft-IFI angular integral, "
            "Kronecker contraction), 0.000e+00 full-vs-focused compare check, paired replay of "
            "regenerated muon scans and 8-batch runs, independently scrambled 16-batch Sobol "
            "integrations for b, c, mu, mass-independence checks (m_q -> m_mu), cutoff scans, "
            "batch bootstrap and jackknife. See data/ifi_summary.json."
        ),
        "weakest_step": (
            "Model scale factors and the additive transfer to pole observables are assumptions. "
            "Multiphoton hard-FSR uses a collinear ISR-like factor rather than exact 3-body Dalitz "
            "kinematics. Hadronic tau sensitivities are heuristic."
        )
    }


def equivalent(a, b):
    """Allow floating-point roundoff in unrounded machine-readable fields."""
    if type(a) is not type(b):
        return False
    if isinstance(a, dict):
        return a.keys()==b.keys() and all(equivalent(a[k],b[k]) for k in a)
    if isinstance(a, list):
        return len(a)==len(b) and all(equivalent(x,y) for x,y in zip(a,b))
    if isinstance(a, float):
        return math.isclose(a,b,rel_tol=3e-10,abs_tol=1e-14)
    return a==b


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="fail on stale tables or result")
    args = parser.parse_args()
    final, audit = [json.loads((ROOT / "data" / fn).read_text()) for fn in
                    ("final_budget.json", "ifi_summary.json")]
    blocks = summary_blocks(final, audit)
    blocks.update(support_blocks(*(json.loads((ROOT/"data"/fn).read_text()) for fn in
                                    ("semi_analytic_results.json","tau_qed_results.json"))))
    updated = {}
    targets = ["solution.md", "README.md", "issue.md"]
    if (ROOT / "ISSUE.md").exists():
        targets.append("ISSUE.md")
    for fn in targets:
        doc = (ROOT/fn).read_text()
        if fn == "solution.md":
            tags = [t for t in blocks if t != "rates_summary"]
        elif fn in ("ISSUE.md", "issue.md"):
            tags = ("rates_summary", "headline")
        else:
            tags = ("headline",)
        for tag in tags:
            left, right = f"<!-- begin:{tag} -->", f"<!-- end:{tag} -->"
            block = blocks[tag]
            if fn=="solution.md":
                block = block.replace("Section 7 of [the solution](solution.md)", "Section 7")
            content = left + "\n\n" + block + "\n\n" + right
            doc, n = re.subn(re.escape(left) + ".*?" + re.escape(right),
                             lambda m: content, doc, flags=re.DOTALL)
            if n != 1:
                raise RuntimeError(f"expected one block {tag} in {fn}")
        updated[fn] = doc
    updated["result.json"] = json.dumps(record(final, audit), indent=2, ensure_ascii=False,
                                        allow_nan=False) + "\n"
    for fn, content in updated.items():
        if args.check:
            disk = (ROOT/fn).read_text()
            same = equivalent(json.loads(disk),json.loads(content)) if fn.endswith(".json") else disk==content
            if not same:
                raise SystemExit(f"stale numerical content in {fn}")
        else:
            (ROOT/fn).write_text(content)
    print("Verified displayed tables and result.json." if args.check else "Wrote review tables and result.json.")


if __name__ == "__main__":
    main()
