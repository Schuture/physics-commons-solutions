#!/usr/bin/env python3
"""Render the numerical supplement from data_summary.json."""
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
LABELS = {"lam1o3": "1/3", "lam1": "1", "lam01": "0.10"}


def spread(pair, digits=4):
    return "–".join(f"{v:.{digits}f}" for v in pair)


def table(cols, rows):
    return ["| " + " | ".join(cols) + " |", "|" + "---:|" * len(cols),
            *("| " + " | ".join(map(str, row)) + " |" for row in rows), ""]


def build(data):
    series = data["series"]
    text = ["# Numerical tables for PC-013976", "",
            "These tables use the archived stationary data. See [the solution](solution.md) for definitions, "
            "limitations and the finite-size interpretation. All logarithms are natural. "
            "The displayed χ² is the weighted residual sum, without division by the nominal degrees of freedom. "
            "The model names and full precision values are in [data_summary.json](data_summary.json).", "",
            "## 1. Tail measurements", "",
            "Each entry is the estimated probability ± the standard error across M chains of T avalanches each. "
            "The last column is the boundary event for these odd sizes.", ""]
    for tag, ser in series.items():
        text += [f"### λ = {LABELS[tag]}", ""]
        rows = []
        for r in ser["rows_compact"]:
            vals = [f"{p:.6f} ± {se:.6f}" for _,p,se in
                    (r["P"][a] for a in ("0.10", "0.25", "0.40", "max"))]
            rows.append([r["n"], f'{r["M"]} × {r["T"]}', *vals])
        text += table(["n", "M × T", "a = 0.10", "a = 0.25", "a = 0.40", "max"], rows)

    text += ["## 2. Varying the correction at a = 0.25", "",
             "The model is $P=C n^{-\\beta}(1+b n^{-w})$. Each row fixes $w$ and fits three parameters "
             "directly to $P$. SE is the local error of β conditional on this choice and on the weights. "
             "The relative correction in the penultimate column is $b n^{-w}$ at the smallest sample size.", ""]
    for tag, ser in series.items():
        text += [f"### λ = {LABELS[tag]} with {len(ser['ns'])-3} nominal degrees of freedom", ""]
        rows = [[w, f"{u['beta']:.6f}", f"{u['se']:.6f}", f"{u['C']:.5f}",
                 f"{u['b']:.5f}", f"{u['relative_term_n_min']:.5f}", f"{u['chi2']:.4f}"]
                for w,u in ser["fits"]["0.25"]["mult_free_beta"].items()]
        text += table(["w", "β", "SE", "C", "b", "Correction at n = 101", "χ²"], rows)

    text += ["## 3. All original fit fractions", "",
             "The ranges over w use all 19 fixed choices. The reciprocal columns use identical weights on "
             "$1/P$ for $c_1+c_2 n^\\beta$ and $c_1+c_2(\\log n)^k$. Each fixed-w or reciprocal "
             "fit has the indicated nominal degrees of freedom. The shifted log is fitted on the P scale. "
             "An asterisk marks its pure-power limit. The boundary ('max') is tabulated separately from "
             "the six interior fractions in each series.", ""]
    for tag, ser in series.items():
        text += [f"### λ = {LABELS[tag]} with {len(ser['ns'])-3} nominal degrees of freedom", ""]
        rows = []
        for a, f in ser["fits"].items():
            u, v, l = f["pade_free"], f["log_corrected"], f["polylog"]
            rows.append([a, spread(f["mult_beta_range"]), spread(f["mult_chi2_range"], 2),
                         f"{u['beta']:.4f}", f"{u['chi2']:.2f}", f"{v['k']:.4f}",
                         f"{v['chi2']:.2f}", f"{l['chi2']:.2f}" +
                         ("\\*" if l["status"] == "power_limit" else "")])
        text += table(["a", "β range", "χ² range", "Recip. power β", "χ²", "Recip. log k",
                       "χ²", "Shifted log χ²"], rows)

    text += ["## 4. Fits on the same probability scale", "",
             "Each column uses $\\sum_i[(P_i-f_i)/s_i]^2$. The pure power has two parameters. "
             "Both reciprocals have three. The shifted log has three in its interior. "
             "At a limiting power (marked with an asterisk) only two power parameters remain. "
             "The value in that column is an infimum.", ""]
    rows = []
    for tag, ser in series.items():
        for a, f in ser["fits"].items():
            vals = [f"{f[key]['chi2']:.3f}" for key in ("power_P","polylog","pade_P","log_corrected_P")]
            if f["polylog"]["status"] == "power_limit":
                vals[1] += "\\*"
            rows.append([LABELS[tag], a, len(ser["ns"]), *vals])
    text += table(["λ", "a", "Sizes", "Pure power", "Shifted log", "Reciprocal power", "Reciprocal log"], rows)

    text += ["## 5. Size windows at a = 0.25", "",
             "Each window has its own fit. The first two ranges show variation across fixed w on the P scale. "
             "The last four columns use fits on the inverse probability scale. SE in parentheses applies only "
             "to the reciprocal power exponent. Short windows can give unstable fits.", ""]
    rows = []
    for tag, ser in series.items():
        for item in (dict(ns=ser["ns"], **ser["fits"]["0.25"]), *ser["sensitivity_025"].values()):
            ns, u, v = item["ns"], item["pade_free"], item["log_corrected"]
            rows.append([LABELS[tag], f"{ns[0]}–{ns[-1]}", len(ns)-3, spread(item["mult_beta_range"]),
                         spread(item["mult_chi2_range"],2), f"{u['beta']:.4f} ({u['se']:.4f})",
                         f"{u['chi2']:.3f}", f"{v['k']:.4f}", f"{v['chi2']:.3f}"])
    text += table(["λ", "n range", "dof", "β range", "χ² range", "Power β (SE)", "χ²", "Log k", "χ²"], rows)

    text += ["## 6. Increasing the shift at a = 0.25", "",
             "For fixed $c_0$ the other two parameters of $C/(\\log n+c_0)^k$ are refitted on the P scale. "
             "The logarithm of the amplitude is displayed because C itself can overflow. "
             "Each final line uses the pure-power limit.", ""]
    rows = []
    for tag, ser in series.items():
        pl = ser["fits"]["0.25"]["polylog"]
        for t in pl["fixed_shift"]:
            rows.append([LABELS[tag], f"{t['c0']:g}", f"{t['k']:.5g}", f"{t['log_C']:.6g}", f"{t['chi2']:.6f}"])
        rows.append([LABELS[tag], "∞", "∞", "∞", f"{pl['chi2']:.6f}"])
    text += table(["λ", "Shift", "k", "log C", "χ²"], rows)

    text += ["## 7. Stationarity diagnostics", "",
             "The jump and exit deviations are measured in empirical chain standard errors from their "
             "stationary expectations. The jump share counts the fraction of all jumps in avalanches reaching "
             "at least one quarter of the box length, rounded down. Occupancy variance uses the whole box.", ""]
    rows = []
    for tag, ser in series.items():
        for r in ser["rows_compact"]:
            rows.append([LABELS[tag], r["n"], f"{r['rho']:.6f}",f"{r['var_occ']:.3f}",
                         f"{r['av_ex']:.5f}", f"{r['z_ex']:+.2f}", f"{r['z_jmp']:+.2f}",
                         f"{100*r['jump_share_025']:.2f}%"])
    text += table(["λ", "n", "Density", "Occ. variance", "Mean exits", "Exit z", "Jump z", "Jump share"], rows)

    text += ["## 8. Dependence on distance inside a fixed box", "",
             "Each group uses the largest n in that series. Multiplication by $m^{1/4}$ is a diagnostic "
             "for the proposed quarter power. These thresholds share a histogram.", ""]
    rows = []
    for tag, ser in series.items():
        for r in ser["bulk_at_largest_n"]:
            rows.append([LABELS[tag], ser["ns"][-1], r["m"], f"{r['p']:.6f}", f"{r['m_quarter_times_p']:.4f}"])
    text += table(["λ", "n", "m", "P(R ≥ m)", "$m^{1/4} P(R ≥ m)$"], rows)
    return "\n".join(text)


if __name__ == "__main__":
    src = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "data_summary.json"
    out = Path(sys.argv[2]) if len(sys.argv) > 2 else HERE / "fit_tables.md"
    out.write_text(build(json.loads(src.read_text())))
