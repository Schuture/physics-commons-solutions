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
    s4d = show_d(mu[S4]["CEEX2_minus_noIFI"])
    vr = show_d(mu[V99]["CEEX2_minus_noIFI"])
    rb, rc = [show_r(matched[f]["guarded"]) for f in ("b","c")]
    split = comp["realistic_S4_vs_S2"]
    tight = comp["S3_tight_bare"]
    umu = final["budgets_by_selection_current"][S4]["AFB_mu"]
    out = {}
    out["headline"] = (
        f"Under matched **S4** cuts, the new muon initial–final interference (IFI) shift is **({s4d}) × 10⁻⁴**. "
        f"The revised absolute asymmetry uncertainty ratios to muons are **{rb} for b** and **{rc} for c**. "
        f"{percentile_summary(matched)}"
        f"Using S2 for muons and keeping S4 for quarks gives {show_r(split['b']['guarded'])} "
        f"and {show_r(split['c']['guarded'])}, respectively. Under matched S3 bare cuts "
        f"both are below one ({show_r(tight['b']['guarded'])} and {show_r(tight['c']['guarded'])}).\n\n"
        f"The S4 asymmetry budgets for b, c and μ are {sci(current['AFB_b']['total_modeling'])}, "
        f"{sci(current['AFB_c']['total_modeling'])} and {sci(umu['total_modeling'])}. "
        f"The S2 muon budget is {sci(current['AFB_mu']['total_modeling'])}. "
        "All ± values here are numerical standard errors (SEs). The ratios keep the posted "
        "one-SE allowance in the IFI model. Section 7 of [the solution](solution.md) also gives "
        "the matched result without that allowance."
    )
    out["scan"] = ("Muon shifts $\\Delta A_{\\rm FB}^{\\rm IFI}$ in units of $10^{-4}$ "
                   "with paired, stratified MC SEs. Indices start at zero.\n\n"
                   + table(["Index / scan", "Seed", "Cutoff", "Events", "V_0.99", "S4"], [
                       [f"{v['index']} / {v['scan']}", v["seed"], f"{v['eps']:.0e}",
                        f"{v['n_events']:,}", pair(v[V99], v[V99+"_se"]), pair(v["S4"], v["S4_se"])]
                       for v in audit["conv_mu"]]))
    old = audit["posted_mu"]
    replay = audit["replay"]["eight_batch_check"]
    out["oldcheck"] = (
        f"The largest absolute difference from the archived on/off asymmetries over "
        f"the 15 replays and both cuts is {sci(audit['replay']['max_abs_afb_difference_from_archive'])}. "
        f"At $\\epsilon=10^{{-4}}$ the original eight production batches gave "
        f"({show_d(old[V99])}) × 10⁻⁴ at `V_0.99` (batch SE). Replaying the same eight "
        f"sets of events gives a paired event-based SE of {sci(replay[V99]['paired_iid_se'])} "
        f"there and {sci(replay[S4]['paired_iid_se'])} at S4, compared with the S4 "
        f"batch SE of {sci(old[S4]['se'])}. The scatter of only eight batches is itself "
        f"imprecise. The independent higher-statistics estimate at `V_0.99` is "
        f"**({vr}) × 10⁻⁴**. The review reports (+1.8 ± 1.3) × 10⁻⁴ from a separate "
        "12-million-event run, which is excluded from our estimates. The earlier comparison treated noisy scan values as "
        "fixed benchmarks. We draw no analytic or cutoff-independence conclusion from them."
    )
    other = sorted(audit["other_runs"].values(), key=lambda r: -r["metadata"]["eps"])
    if len(other) > 1:
        scans = []
        for record in other:
            meta, cuts = record["metadata"], record["selections"]
            scans.append([f"{meta['eps']:.0e}", meta["batch_seeds"][0], meta["n_batches"],
                          f"{meta['n_points']:,}", show_d(cuts[V99]["CEEX2_minus_noIFI"]),
                          show_d(cuts[S4]["CEEX2_minus_noIFI"])])
        out["oldcheck"] += (
            "\n\n**Independent cutoff check.** These shorter scrambled integrations use the "
            "method of Section 3.4. The three proposal counts per batch are 4,096, 65,536 "
            "and 262,144. Each row uses a separate sequence of consecutive seeds. The two "
            "shift columns are in units of $10^{-4}$ and include the between-batch SE.\n\n"
            + table(["Cutoff", "First seed", "Batches", "Points", "V_0.99", "S4"], scans)
            + "\n\nThese are diagnostic runs. Their central values can vary with the "
            "separator as well as with integration noise. None is averaged into the "
            "higher-statistics result or used as an analytic reference."
        )
        if "check_mu_eps6" in audit["other_runs"]:
            noisy = audit["other_runs"]["check_mu_eps6"]["selections"][V99]
            lo, hi = noisy["ifi_batch_min_max"]
            bounds = f"{lo*1e4:+.2f} to {hi*1e4:+.2f}".replace("-", "−")
            out["oldcheck"] += (
                " At the smallest cutoff the individual `V_0.99` batch differences range from "
                f"{bounds} in these units. A smaller separator need not give a smaller "
                "integration error at fixed point count."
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
    pilot = audit["other_runs"]["check_mu_small"]
    meta = pilot["metadata"]
    sizes = ", ".join(f"{n:,}" for n in meta["counts"])
    out["stability"] = (
        "Paired IFI differences and SEs in units of $10^{-4}$. The halves are disjoint. "
        "The full and pooled columns reuse the same points.\n\n"
        + table(["Flavor / cut", "First half", "Second half", "Full batch mean", "Pooled"], rows)
        + "\n\nThe S4 muon result involves a large cancellation. Dividing each stratum’s "
        "signed sum by its **scheme’s full** total weight before differencing, the "
        "zero-, one- and multiple-photon contributions to the pooled shift are "
        + ", ".join(f"{contrib[k]*1e4:+.2f}".replace("-", "−") for k in ("zero", "one", "multi"))
        + " in units of $10^{-4}$, respectively. This is why small absolute integration "
        "errors matter even when the total cross sections look stable."
        f"\n\nA [smaller muon run](data/ifi/check_mu_small.json) at the same cutoff uses "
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
        ratios.append([lbl, *(f"{a[f]['posted']:.3f}" for f in ("b", "c")),
                       *(show_r(a[f]["guarded"]) for f in ("b", "c"))])
        rates.append([lbl, sci(r["Rb_over_Rmu_abs"]), f"{r['Rb_over_Rmu_rel']:.3f}",
                      sci(r["Rc_over_Rmu_abs"]), f"{r['Rc_over_Rmu_rel']:.3f}"])
    out["ratios"] = table(["Selection", "Posted b", "Posted c", "Revised b ± SE", "Revised c ± SE"], ratios)
    out["rates"] = table(["Selection","b absolute","b relative","c absolute","c relative"], rates)
    recal = audit["S4_posted_except_mu_ifi"]["new_mu_ifi_only"]
    prior = audit["S4_posted_except_mu_ifi"]["posted"]
    b4, c4 = (nominal[f]["selections"][S4] for f in ("b", "c"))
    legacy_c = final["budgets_by_selection_current"][S4]["AFB_c"]["paired_diffs_legacy_diagnostics"]
    def allowance(t):
        return t["se_input"]/(abs(t["shift"])+t["se_input"])
    out["precision"] = (
        f"The $s_d$ term accounts for {allowance(prior):.1%} of the original "
        f"muon IFI component and {allowance(recal):.1%} of the revised one. "
        f"Updating **only** the S4 muon IFI input gives "
        f"{recal['b']:.3f} ± {recal['conditional_mc_se']['b']:.3f} for b and "
        f"{recal['c']:.3f} ± {recal['conditional_mc_se']['c']:.3f} for c. "
        "Only this new input is resampled here, holding the old quark totals and muon FSR fixed. "
        "The revised columns above update both IFI and no-FSR differences for **all three** flavors.\n\n"
        "Updating the numerator matters especially for charm. Its S4 IFI shift changes from "
        f"({show_d(legacy_c['CEEX2_minus_noIFI'])}) × 10⁻⁴ to "
        f"({show_d(c4['CEEX2_minus_noIFI'])}) × 10⁻⁴. The smaller magnitude and the much "
        f"smaller SE allowance drive the decrease in the charm budget from {sci(c4['posted_u'])} "
        f"to {sci(c4['guarded']['total'])}. The b budget rises from {sci(b4['posted_u'])} "
        f"to {sci(b4['guarded']['total'])}.\n\nThe table below shows "
        "the numerical uncertainty and the effect of removing the one-SE allowance at matched S4.\n\n"
    )
    rows = []
    for f in ("b","c"):
        g = matched[f]["guarded"]
        lo, hi = g["bootstrap_p025_p975"]
        rows.append([f, show_r(g), f"[{lo:.3f}, {hi:.3f}]", f"{g['jackknife_se']:.3f}",
                     show_r(matched[f]["without_guard"])])
    out["precision"] += table(["S4", "Posted rule, new data", "2.5–97.5 percentiles",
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
    rb, rc = [show_r(match[f]["guarded"]) for f in ("b","c")]
    current = final["summary_current_realistic"]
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
            "Illustrative Z-pole parton-level QED and secondary-pair sensitivity budgets. "
            "The absolute forward-backward asymmetry uncertainty ratios depend on the selections. "
            f"Matched S4 gives u(A_FB^b)/u(A_FB^mu) = {rb} and u(A_FB^c)/u(A_FB^mu) = {rc} "
            "(numerical SEs with the posted IFI allowance). "
            f"{percentile_summary(match)}The old ordering is withdrawn. "
            f"The respective b, c and mu asymmetry budgets are {orders['AFB_b']['u']:.2e}, "
            f"{orders['AFB_c']['u']:.2e} and {y['total']:.2e}. "
            f"The S4 muon IFI shift is ({show_d(mu[S4]['CEEX2_minus_noIFI'])}) x 10^-4. "
            "At S4 u(R_b)=8.25e-6, u(R_c)=1.14e-5, with relative ratios to R_mu of 0.165 and 0.284. "
            "Tau sensitivities 1.33e-3 and 1.00e-3 are dominated by heuristic hadronic decay variations."
        ),
        "modeling_budgets": orders,
        "S4_mu_IFI": mu[S4]["CEEX2_minus_noIFI"],
        "V_0.99_mu_IFI": mu[V99]["CEEX2_minus_noIFI"],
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
            "The ratio error bars reflect numerical integration conditional on the weights, "
            "epsilon=1e-4, cuts and fixed modeling prescriptions."
        ),
        "still_open": (
            "Detector-level pole extraction, shower and hadronization effects, exact two-photon "
            "and higher-order amplitudes, mixed QED-QCD, four-fermion angular migration, "
            "cutoff dependence and calibrated tau decay effects."
        ),
        "closest_prior_result": (
            "The ESPPU working group, arXiv:2609.18607 Sec. 2.1.1 and Table 2, motivates "
            "the heavy-flavor inclusivity comparison and gives leptonic QED reference scales."
        ),
        "searches": ["The supplied issue, review and archived data", "References in solution.md"],
        "verification": (
            "Paired replay of both archived muon scans and the eight production batches, "
            "independently scrambled integration for b, c, mu, batch bootstrap and jackknife. "
            "The unsupported V_0.99 analytic validation is withdrawn. See data/ifi_summary.json."
        ),
        "weakest_step": (
            "Model scale factors and the additive transfer to pole observables are assumptions. "
            "The multiphoton interference weight is approximate. Hadronic tau sensitivities are heuristic."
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
    for fn in ("solution.md", "README.md", "issue.md"):
        doc = (ROOT/fn).read_text()
        for tag in blocks if fn=="solution.md" else ("headline",):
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

