#!/usr/bin/env python3
"""Render or verify the numerical tables for PC-007932 using summary_analysis.json."""
import argparse
import csv
import io
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
MODELS = {
    "poly": "poly_N1500", "m2": "m2_N1500",
    "minf": "minf_N1500", "kalj": "kalj_N1000",
}
NAMES = {"poly": "polynomial", "m2": "m=2", "minf": "m=∞", "kalj": "KA-LJ"}
# Group the three protocol-matched contrasts, then the three comparisons with KA-LJ.
PAIRS = [(a, b) for j, b in enumerate(MODELS) for a in list(MODELS)[:j]]
CLASSES = ["FB", "SM", "EH_lin5+", "EH_VP5+", "ST_PT", "SF_PF"]
PRIMARY = "[0.01,0.50]"
WIDE = "[0.05,0.70]"


def table(headers, rows, ntext=2):
    def row(xs):
        assert len(xs) == len(headers)
        return "| " + " | ".join(map(str, xs)) + " |"
    return "\n".join([row(headers), row(["---"] * ntext + ["---:"] * (len(headers) - ntext)),
                      *(row(xs) for xs in rows)])


def model_records(summary, classes):
    for code, dataset in MODELS.items():
        for c in classes:
            yield NAMES[code], c, summary["datasets"][dataset]["classes"][c]


def fit_table(summary, classes):
    def fit(s):
        return f"{s['beta']:.2f} [{s['ci_lo']:.2f}, {s['ci_hi']:.2f}] ({s['n']})"
    headers = ["Model", "Class", "Configs", r"$10^4\mathcal F_{>}$", r"$10^4\mathcal F_{<}$",
               "Primary β [95% CI] (modes)", "Wider β [95% CI] (modes)"]
    return table(headers, [
        [a, c, r["n_cfgs"], f"{1e4*r['F_gen_0.5w0']:.3f}", f"{1e4*r['F_ult_0.5w0']:.3f}",
         *(fit(r["windows"][w]["gen"]) for w in (PRIMARY, WIDE))]
        for a, c, r in model_records(summary, classes)])


def comparison(summary, a, b, c, w):
    return summary["comparisons"][f"{MODELS[a]}_vs_{MODELS[b]}__{c}__{w}"]


def contrast_table(summary, w):
    headers = ["A − B", "Class", "Modes A / B", "Δβ [95% CI]", "z", "KS D", "KS p"]
    if w == PRIMARY:
        headers.append("F(B) / F(A)")
    rows = []
    for a, b in PAIRS:
        for c in ("FB", "SM"):
            r = comparison(summary, a, b, c, w)
            row = [f"{NAMES[a]} − {NAMES[b]}", c, f"{r['nA']} / {r['nB']}",
                   f"{r['d_beta']:+.3f} [{r['ci_lo']:+.3f}, {r['ci_hi']:+.3f}]",
                   f"{r['z']:+.2f}", f"{r['ks2_stat']:.4f}", f"{r['ks2_pval']:.4g}"]
            if w == PRIMARY:
                row.append(f"{r['amp_ratio_B_over_A_0.5w0']:.2f}")
            rows.append(row)
    return table(headers, rows)


def lower_windows(summary):
    def cells(r, w):
        f = r["windows"][w]["gen_aic"]
        h = f["hypotheses"]
        return [f"{f['beta_mle']:.2f} ({f['n']})",
                ", ".join(f"{h[b]['dAIC_vs_free']:+.1f}" for b in ("3.0", "4.0", "5.0", "6.5"))]
    return table(["Model", "Class", "β to 0.35 (n)", "ΔAIC at 0.35", "β to 0.45 (n)", "ΔAIC at 0.45"],
                 [[a, c, *cells(r, "[0.01,0.35]"), *cells(r, "[0.01,0.45]")]
                  for a, c, r in model_records(summary, ["FB", "SM"])])


def status_table(summary):
    rows = []
    for a, dataset in MODELS.items():
        ds = summary["datasets"][dataset]
        q, cs = ds["qc"], ds["classes"]
        n = q["n_FB_tot"]
        rows.append([NAMES[a], f"{q['FB_K_mean']:.2f}", f"{q['FB_G_mean']:.2f}",
                     f"{q['FB_p_mean']:.2f}", f"{n-cs['EH_lin5+']['n_cfgs']}/{n}",
                     f"{n-cs['EH_VP5+']['n_cfgs']}/{n}",
                     f"{q['n_SM_negM5']}/{q['n_SM_tot']}", q["aqs_n"],
                     f"{100*q['aqs_frac_ST_PT']:.1f}%", f"{100*q['aqs_frac_SF_PF']:.1f}%"])
    return table(["Model", "K", "G", "p", "FB lin5−", "FB VP5−", "SM VP5−",
                  "AQS", "ST_PT", "SF_PF"], rows, ntext=1)


def contrast_csv(summary):
    """Retain the class and size identifiers even where selections coincide."""
    dest = io.StringIO()
    writer = csv.writer(dest, lineterminator="\n")
    writer.writerow(["A", "B", "class", "window_w0", "nA", "nB", "beta_A", "beta_B", "d_beta",
                     "ci_lo", "ci_hi", "z", "ks2_stat", "ks2_pval", "F_B_over_A_at_0.5w0"])
    for key, r in summary["comparisons"].items():
        pair, c, w = key.split("__")
        writer.writerow([*pair.split("_vs_"), c, w,
                         *(r[k] for k in ("nA", "nB", "beta_A", "beta_B", "d_beta",
                                          "ci_lo", "ci_hi", "z", "ks2_stat", "ks2_pval",
                                          "amp_ratio_B_over_A_0.5w0"))])
    return dest.getvalue()


def result_intervals(summary):
    out = {}
    for w in (PRIMARY, WIDE):
        out[w] = {}
        for a, b in PAIRS:
            by_class = {}
            for c in ("FB", "SM"):
                r = comparison(summary, a, b, c, w)
                by_class[c] = {"delta_beta": r["d_beta"], "ci95": [r["ci_lo"], r["ci_hi"]],
                               "z": r["z"], "ks_D": r["ks2_stat"], "ks_p": r["ks2_pval"],
                               "n_modes": [r["nA"], r["nB"]]}
            out[w][f"{a} - {b}"] = by_class
    return out


def participation_table(checks):
    head = ["Model", "Class", "0.01–0.50", "0.50–0.60", "0.60–0.70",
            "Wider β", "Also NPR ≤ 300", "Also PR ≤ 0.20"]
    rows = []
    for code, ds in MODELS.items():
        for c in ("FB", "SM"):
            x = checks["checks"][ds][c]
            bins = x["participation_counts"]
            fit = x["fits"][WIDE]
            rows.append([NAMES[code], c,
                         *(f"{bins[k]['NPR_gt_300']}/{bins[k]['n']}" for k in
                           ("[0.01,0.50)", "[0.50,0.60)", "[0.60,0.70)")),
                         *(f"{fit[k]:.2f}" for k in ("beta", "beta_NPR_le_300", "beta_PR_le_0.20"))])
    return table(head, rows)


def contrast_figure(summary):
    """Display both windows on common scales. No significance-based selection."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    names = dict(poly="Polynomial", m2=r"$m=2$", minf=r"$m=\infty$", kalj="KA-LJ")
    labels = [names[a] + "  −  " + names[b] for a, b in PAIRS]
    y = [6.0, 5.0, 4.0, 2.4, 1.4, 0.4]
    styles = [(PRIMARY, 0.13, "#006a80", "o"), (WIDE, -0.13, "#b74912", "s")]
    plt.rcParams.update({"font.family": "DejaVu Sans", "mathtext.fontset": "dejavusans"})
    fig, axes = plt.subplots(1, 2, figsize=(10.8, 5.45), sharex=True, sharey=True)
    fig.subplots_adjust(left=0.217, right=0.98, top=0.79, bottom=0.15, wspace=0.08)
    for i, (ax, c, title) in enumerate(zip(axes, ("FB", "SM"),
                                           ("Fixed box", "Shear minimized"))):
        ax.set_title(title, loc="left", fontsize=12, color="#253746", weight="bold", pad=10)
        ax.set_yticks(y, labels)
        ax.set_xlim(-1.40, 1.67)
        ax.set_ylim(-0.15, 6.55)
        ax.set_xticks([-1.0, -0.5, 0.0, 0.5, 1.0, 1.5])
        ax.set_axisbelow(True)
        ax.grid(axis="x", lw=0.65, color="#dfe7eb")
        ax.axvline(0, lw=1.35, color="#54636f")
        ax.axhline(3.2, color="#b8c4ca", lw=0.9, xmin=-0.50 if not i else 0, clip_on=False)
        for edge in ax.spines.values():
            edge.set_visible(False)
        ax.tick_params(axis="both", length=0, pad=7, colors="#253746")
        for w, offset, color, marker in styles:
            for (a, b), row in zip(PAIRS, y):
                rec = comparison(summary, a, b, c, w)
                d = rec["d_beta"]
                ax.errorbar(d, row+offset, xerr=[[d-rec["ci_lo"]], [rec["ci_hi"]-d]],
                            fmt=marker, markersize=5.6, color=color, markeredgecolor="white",
                            markeredgewidth=0.7, elinewidth=1.65, capsize=3.1, capthick=1.1)
    fig.text(0.026, 0.935, "Differences in fitted density exponents", color="#1c3244",
             fontsize=15, weight="bold")
    fig.text(0.026, 0.881, "First model minus second, with pointwise 95% parent-bootstrap intervals",
             fontsize=10.2, color="#3b5162")
    handles = [Line2D([], [], color=col, marker=marker, lw=1.7, ms=6,
                      label=label) for (_, _, col, marker), label in
               zip(styles, (r"$[0.01,0.50]\,\omega_0$", r"$[0.05,0.70]\,\omega_0$"))]
    fig.legend(handles=handles, frameon=False, ncol=2, loc="upper right",
               bbox_to_anchor=(0.99, 0.97), columnspacing=1.6, handlelength=1.8)
    fig.text(0.026, 0.028, "The top three pairs share the IPL-12 preparation protocol. "
             "KA-LJ is a separate comparison.", color="#3b5162", fontsize=9.8)
    fig.savefig(HERE / "figures/fig5_pairwise_intervals.png", dpi=180, facecolor="white")
    plt.close(fig)



def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--check", action="store_true", help="compare with the published tables without writing")
    args = ap.parse_args()
    summary = json.loads((HERE / "data/summary_analysis.json").read_text())
    # Fail if any pair, stability selection or window is missing.
    for a, b in PAIRS:
        for c in CLASSES:
            for w in (PRIMARY, WIDE, "[0.01,0.45]", "[0.05,0.55]"):
                comparison(summary, a, b, c, w)
    checks = json.loads((HERE / "data/window_checks.json").read_text())
    tables = {"participation": participation_table(checks), "fits": fit_table(summary, CLASSES[:2]),
              "primary": contrast_table(summary, PRIMARY),
              "wide": contrast_table(summary, WIDE), "lower": lower_windows(summary),
              "selections": fit_table(summary, CLASSES[2:]), "stability": status_table(summary)}
    doc = (HERE / "solution.md").read_text()
    for key, data in tables.items():
        begin, end = f"<!-- {key} -->", f"<!-- /{key} -->"
        assert doc.count(begin) == doc.count(end) == 1, key
        prefix, tail = doc.split(begin)
        doc = prefix + begin + "\n" + data + "\n" + end + tail.split(end)[1]
    info = json.loads((HERE / "result.json").read_text())
    info["pairwise"] = result_intervals(summary)
    outputs = {"solution.md": doc, "result.json": json.dumps(info, indent=2, ensure_ascii=False,
                                                              allow_nan=False) + "\n",
               "data/pairwise.csv": contrast_csv(summary)}
    for target, content in outputs.items():
        path = HERE / target
        if args.check:
            if content != path.read_text():
                raise SystemExit(f"Numerical content differs in {target}")
        else:
            path.write_text(content)
    if not args.check:
        contrast_figure(summary)
    verb = "Verified" if args.check else "Rendered"
    print(f"{verb} {len(tables)} tables, {2*2*len(PAIRS)} result contrasts and "
          f"{len(summary['comparisons'])} CSV rows.")


if __name__ == "__main__":
    main()
