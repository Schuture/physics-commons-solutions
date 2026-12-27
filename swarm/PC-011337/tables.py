"""Render the numerical appendix from the three analysis files."""
from pathlib import Path
import json
import math

from study_config import CONFIGS, CENTRAL, BENCHMARK, TARGETS

HERE = Path(__file__).resolve().parent
OBS = ("had_all", "had_EQ2")
LABEL = {"had_all": "inclusive", "had_EQ2": "$2E<Q$"}


def read(filename):
    return json.loads((HERE/filename).read_text())


def pm(record, index=None, n=4):
    v, s = record["value"], record["mc_se"]
    if index is not None:
        v, s = v[index], s[index]
    return f"{v:.{n}f} ± {s:.{n}f}"


def md_table(out, headings, rows):
    def fmt(row):
        assert len(row) == len(headings)
        return "| " + " | ".join(map(str, row)) + " |"
    out.extend(["", fmt(headings), fmt(["---"]+["---:"]*(len(headings)-1))])
    out.extend(fmt(row) for row in rows)
    out.append("")


def angles(out, scan):
    out.extend(["## A. Finite-reference LL markers", "",
                "Kinematics are in GeV and GeV². All angles are in radians. "
                "For each point the first three angles use $a=0.5$ and $L=200$ GeV. "
                "Au(1) and Au(0.5) specify the value of $c_A$. The secant is the change in "
                "$\\ln h$ divided by the change in $\\ln Q_s$ between those gold settings. "
                "The last column uses the finite-angle dipole at $a=0.5$."])
    items = []
    for r in scan["kinematic_scan"]:
        keys = r["by_cut"]["200"]["0.5"]
        items.append([f"{r['sqrt_s']:g}", f"{r['xB']:.0e}", f"{r['Q2']:g}", f"{r['y']:.3f}",
                      *[f"{keys[k]['theta']:.5f}" for k in TARGETS],
                      f"{keys['log_secant']:.4f}", f"{r['au10_checks']['full_dipole']['0.5']['theta']:.5f}"])
    md_table(out, ["$\\sqrt{s}$", "$x_B$", "$Q^2$", "$y$", "$h_p$", "$h_{\\rm Au(1)}$",
                   "$h_{\\rm Au(0.5)}$", "log secant", "full Au(1)"], items)
    out.extend(["### Au(1) cutoff dependence", "",
                "The column pairs below give $(a,L)$ with the reference angle in radians and the "
                "upper momentum limit in GeV. The JSON also gives intermediate limits, "
                "$H(a)$, residuals and all proton and weak-input results."])
    pairs = (("0.3","200"), ("0.5","25"), ("0.5","200"), ("0.5","400"),
             ("1.3","25"), ("1.3","200"), ("1.3","400"))
    items = []
    for r in scan["kinematic_scan"]:
        items.append([f"{r['sqrt_s']:g}", f"{r['xB']:.0e}", f"{r['Q2']:g}",
                      *[f"{r['by_cut'][L][a]['au10']['theta']:.6f}" for a, L in pairs]])
    md_table(out, ["$\\sqrt{s}$", "$x_B$", "$Q^2$", *[f"({a}, {L})" for a, L in pairs]], items)


def sampling(out, groups, names):
    out.extend(["## B. Octet samples", "",
                "All triplets are in the order p / Au(1) / Au(0.5). The batch count and attempted "
                "events per batch apply to each target separately. Rejections are failed hadronizations. "
                "Clipping is the percentage of generated hard pairs with $x_g>0.01$ for which the dipole is evaluated at "
                "the grid edge. It is counted before fragmentation. The ± gives one MC standard error in percentage points. A cut of 0.01 or less excludes clipping by construction. All groups use independent random streams."])
    items = []
    for name in names:
        v = groups[name]
        design = v["design"]
        rejected = " / ".join(str(v["rejected"][k]) for k in TARGETS)
        clip = v["xg_clipped"]
        clipped = " / ".join(f"{x*100:.2f} ± {e*100:.2f}" if x else "0"
                             for x,e in zip(clip["value"],clip["mc_se"]))
        items.append([f"`{name}`", f"{design['sqrt_s']:g}", f"{design['xB']:.0e}", f"{design['Q2']:g}",
                      f"{design['xg_max']:.3f}", f"{design['n_batches']} × {design['n_each']:,}",
                      rejected, clipped])
    md_table(out, ["Point or variation", "$\\sqrt{s}$", "$x_B$", "$Q^2$", "$x_g$ cut",
                   "Batches × attempts", "Rejected", "Clipped (%)"], items)


def comparisons(out, groups, names):
    out.extend(["## C. Low-band comparisons", "",
                "The first bin is $[0.20,0.35)$ at 89 GeV and $[0.10,0.25)$ elsewhere. "
                "Within each ensemble we use paired batch MC standard errors. Section E combines independent ensembles. The physical input is an octet "
                "pair throughout. $S_Q$ is the signed secant in $\\ln Q_s(x_B)$.",
                "", "### Final state"])
    items = []
    for name in names:
        for obs in OBS:
            p = groups[name]["observables"][obs]["profile"]
            items.append([f"`{name}`", LABEL[obs], *[pm(p[k], 0) for k in
                          ("R1", "R05", "delta_R", "secant_cA", "secant_log_Qs")]])
    md_table(out, ["Point or variation", "Selection", "$R(1)$", "$R(0.5)$", "$\\delta R$", "$S_c$", "$S_Q$"], items)
    out.extend(["### Hard pair, cut reference and event class", "",
                "The two hard columns use the matched pre-shower pair at $c_A=1$. "
                "$R_{\\rm det}$ is the separate fixed-$x_B$ deterministic reference at $L=200$ GeV. "
                "$D$ uses this reference and the cut final state. $f_{\\ge}$ labels whole events "
                "contributing to the cut Au(1) sample."])
    items = []
    for name in names:
        v = groups[name]
        h = v["observables"]
        ref = v["fixed_x_reference"]["200"]
        items.append([f"`{name}`", *[pm(h[k]["profile"]["R1"], 0) for k in ("hard_qq", "hard_EQ2")],
                      f"{ref['Rdet']:.5f}", pm(ref["D"]), pm(v["matched"]["event_class_fraction_ge"], 1)])
    md_table(out, ["Point or variation", "Hard inclusive", "Hard $2E<Q$", "$R_{\\rm det}$", "$D$", "$f_{\\ge}$"], items)
    out.extend(["### Matched changes in $R(1)$", "",
                "Each change subtracts the hard ratio from the final ratio for the same "
                "accepted events, with a joint jackknife. The last three entries count "
                "low-band hard partons satisfying the individual-energy cut, in the order "
                "p / Au(1) / Au(0.5). Small counts can make the cut hard ratio noisy."])
    items = []
    for name in names:
        v = groups[name]
        counts = v["observables"]["hard_EQ2"]["counts"]
        items.append([f"`{name}`", *[pm(v["matched"][obs]["R_had_minus_hard"]) for obs in OBS],
                      *[int(c[0]) for c in counts]])
    md_table(out, ["Point or variation", "Inclusive", "$2E<Q$", "p count", "Au(1) count",
                   "Au(0.5) count"], items)
    out.extend(["### Dependence of the reference on $L$", "",
                "The three columns refer to the same dipole model, angular bins and quadrature orders."])
    items = [[f"`{k}`"]+[f"{groups[k]['fixed_x_reference'][L]['Rdet']:.7f}" for L in ("25", "200", "400")]
             for k in names if k in {s[0] for s in CONFIGS}]
    md_table(out, ["Point", "25 GeV", "200 GeV", "400 GeV"], items)


def nominal(out, summary):
    out.extend(["## D. Nominal 140 GeV sample split into fifths", "",
                "Five disjoint groups of six batches each give 60,000 events per target per group. "
                "Their errors use the six deletions within that group. The central estimates in "
                "Section C pool the band sums from all 30 batches."])
    items = []
    for obs in OBS:
        sets = summary["nominal_60k_checks"][obs]["groups_of_60000"]
        for i, v in enumerate(sets):
            items.append([LABEL[obs], i+1, *[pm(v[k], n=5) for k in ("R1", "R05", "delta_R", "secant_log_Qs")]])
    md_table(out, ["Selection", "Group", "$R(1)$", "$R(0.5)$", "$\\delta R$", "$S_Q$"], items)
    out.extend(["### Eight-bin profile used in the figure", "",
                "The positions are geometric centres. Each profile is normalized over these eight "
                "bins, separately from the three-band results."])
    g = summary["octet"][CENTRAL]
    b = g["design"]["fine_edges"]
    items = []
    for obs in OBS:
        f = g["fine"][obs]
        for i, (lo, hi) in enumerate(zip(b, b[1:])):
            items.append([LABEL[obs], f"{math.sqrt(lo*hi):.4f}", pm(f["R1"], i),
                          pm(f["R05"], i), pm(f["delta_R"], i)])
    md_table(out, ["Selection", "$\\theta$ (rad)", "$R(1)$", "$R(0.5)$", "$\\delta R$"], items)


def settings(out, summary, old):
    out.extend(["## E. Octet Lund variations", "",
                "Each entry subtracts the nominal setting from the indicated setting. "
                "The two ensembles being compared are independent. The uncertainty "
                "on a difference is calculated using both MC variances."])
    items = []
    for key, diffs in summary["changes_relative_to_nominal"].items():
        for obs in OBS:
            items.append([key, LABEL[obs], *[pm(diffs[obs][k]) for k in ("R1", "R05", "delta_R", "secant_log_Qs")]])
    md_table(out, ["Variation", "Selection", "Shift of $R(1)$", "Shift of $R(0.5)$",
                   "Change of $\\delta R$", "Change of $S_Q$"], items)
    out.extend(["## F. Historical 10,000-event samples", "",
                "For comparison with the posted numbers only. The 11 settings below use the "
                "same variation for both targets, including the baseline. The original runs reuse "
                "hard samples. Their ten-block MC errors are conditional and omit independent "
                "hard-pool redraws. No probability is assigned to their half-range."])
    items = []
    for name in summary["historical_10k"]["variants"]:
        v = old["eic_140_systematics"][name]
        items.append([f"`{name}`", *[f"{v[k]['R_lo']:.5f} ± {v[k]['R_lo_err']:.5f}" for k in OBS]])
    md_table(out, ["Setting", "Inclusive", "$2E<Q$"], items)
    out.extend(["The replay deletes blocks jointly within each original comparison. In the facility run "
                "the proton events coincide. In the variant run only the proton hard sample is common. "
                "The rows below are superseded by Section C for inference about the model."])
    items = []
    for name, block in summary["original_conditional_MC"].items():
        for obs in OBS:
            p = block[obs]
            items.append([name, LABEL[obs], *[pm(p[k], n=5) for k in ("R1", "R05", "delta_R", "secant_cA", "secant_log_Qs")]])
    md_table(out, ["Comparison", "Selection", "$R(1)$", "$R(0.5)$", "$\\delta R$", "$S_c$", "$S_Q$"], items)


def render(scan, summary, old):
    out = ["# Numerical appendix to PC-011337", "",
           "See [the solution](solution.md) for definitions and limitations. This file is generated by `tables.py`.", ""]
    groups = summary["octet"]
    names = [BENCHMARK] + [c[0] for c in CONFIGS if c[0] != BENCHMARK] + ["central_hard", "central_soft"]
    assert set(names) == set(groups)
    angles(out, scan)
    sampling(out, groups, names)
    comparisons(out, groups, names)
    nominal(out, summary)
    settings(out, summary, old)
    return "\n".join(out)


if __name__ == "__main__":
    text = render(read("nec_cgc_parton_results.json"), read("qs_identifiability_results.json"),
                  read("pythia_nec_results.json"))
    (HERE/"tables.md").write_text(text)
