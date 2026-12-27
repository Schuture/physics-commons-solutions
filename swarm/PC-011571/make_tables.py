#!/usr/bin/env python3
"""Reproduce the two seeded-check tables in solution.md. No simulation needed."""
import argparse
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
TEMPS = ("0.50", "0.14", "0.08")
WEIGHTS = ("w_CR_exc", "w_nonPW_band", "w_Aproj_d")


def joined(values, digits=3):
    return ", ".join(f"{v:.{digits}f}" for v in values)


def triplet_rr(fits):
    return " / ".join(f"{fits[k]['beta']:.2f}" for k in WEIGHTS)


def generate_window(rerun):
    n = rerun["frequency"]["0.50"]["n_cfg"]
    fits = rerun["fits"]
    boundary = fits["common"]["0.50"]["window"][0]
    out = [
        r"**Window check on the regenerated subset.** "
        + f"The first {n} seeds per preparation (Sec. 3.3) allow direct refits. "
        + r"We compare the original limits with a common lower boundary equal to the largest original $\omega_{T1}$ and then lower the upper cut. "
        + "Entries are point estimates in the order CR / PW / D.",
        "",
        r"| $T_p$ | Original limits | $[" + f"{boundary:.5f}" + r",0.60]$ | $["
        + f"{boundary:.5f}" + r",0.50]$ |",
        "|---|---:|---:|---:|"
    ]
    for tp in TEMPS:
        cols = [tp] + [triplet_rr(fits[x][tp]) for x in ("posted","common","common_short")]
        out.append("| "+" | ".join(cols)+" |")
    out.extend(["", "Comparisons across columns hold the samples and filters fixed. "
                "This table uses fewer samples than the main comparison. "
                "For each window we also computed the difference between the two colder preparations "
                "using 5,000 independent pairs of configuration resamples. "
                "The following entries give the subset difference and its 95% percentile interval.",
                "", r"| $\hat\beta(0.08)-\hat\beta(0.14)$ | CR | PW | D |",
                "|---|---:|---:|---:|"])
    for key, label in (("posted","Original limits"), ("common","Common lower cut"),
                       ("common_short","Common lower cut, upper 0.50")):
        row = [label]
        for wt in WEIGHTS:
            x = fits[key]["0.08 minus 0.14"][wt]
            row.append(f"{x['delta']:+.2f} [{joined(x['ci95'],2)}]".replace("-", "−"))
        out.append("| "+" | ".join(row)+" |")
    intervals = fits["posted"]["0.08 minus 0.14"]
    n_above = sum(intervals[wt]["ci95"][0] > 0 for wt in WEIGHTS)
    if n_above == 3:
        out.extend(["", "At the original limits all three subset intervals lie above zero. "
                    "The larger archived ensembles give smaller contrasts and the approximate "
                    "intervals for those contrasts include zero."])
    elif n_above == 0 and all(intervals[wt]["ci95"][1] >= 0 for wt in WEIGHTS):
        out.extend(["", "At the original limits all three subset intervals include zero."])
    else:
        out.extend(["", f"At the original limits {n_above} of the three subset intervals lie wholly above zero."])
    first = fits["posted"]["0.14 minus 0.50"]
    results = [f"{first[k]['delta']:+.2f} [{joined(first[k]['ci95'],2)}]".replace("-", "−")
               for k in WEIGHTS]
    out.extend(["", r"For the first step, $0.14$ minus $0.50$, this same subset at the original limits gives "
                + ", ".join(results[:2]) + " and " + results[2] + " for CR, PW and D, using unrounded fits."])
    return "\n".join(out)


def generate_frequency(rerun):
    freq = rerun["frequency"]
    n = freq["0.50"]["n_cfg"]
    if not all(f["n_cfg"] == n for f in freq.values()):
        raise ValueError("Require a balanced subset")
    out = [
        f"The {n} minima per preparation use sample indices 0–{n-1}. "
        + r"We pool directions satisfying $\lambda\ge c$ within each preparation. The middle 50% describes the spread of frequencies. "
        + r"The 95% interval for the median uses 5,000 configuration resamples. The last three columns count directions according to $\Omega$.",
        "",
        r"| $T_p$ | Directions | Median $\Omega$ [middle 50%] | 95% for median | $<\omega_{T1}$ | In band | $>0.60$ |",
        "|---|---:|---:|---:|---:|---:|---:|"
    ]
    for tp in TEMPS:
        v = freq[tp]["base"]
        q = v["omega_R"]
        ci = joined(v["omega_R_median_ci95"])
        a, b, c = v["omega_R_counts"]
        out.append(f"| {tp} | {v['n']} | {q['median']:.3f} [{q['p25']:.3f}, {q['p75']:.3f}] "
                   f"| [{ci}] | {a} | {b} | {c} |")
    out.extend([
        "",
        r"To resolve the relation near and above each cut, the next entries give median $\Omega$ (count) in bins of $\lambda/c$.",
        "",
        r"| $T_p$ | $[1,1.25)$ | $[1.25,1.5)$ | $[1.5,2)$ | $[2,\infty)$ |",
        "|---|---:|---:|---:|---:|"
    ])
    for tp in TEMPS:
        bins = freq[tp]["bins_by_lam_over_cut"]
        cells = [tp]
        for name in ("1-1.25","1.25-1.5","1.5-2","2+"):
            x = bins[name]
            cells.append(f"{x['omega_R']['median']:.3f} ({x['n']})" if x["n"] else "— (0)")
        out.append("| "+" | ".join(cells)+" |")
    out.extend(["",
        "At the rounded cuts the medians are "
        + joined([freq[t]["rounded"]["omega_R"]["median"] for t in TEMPS])
        + ". As a check using the same absolute cut for all three, at the largest original cut the medians are "
        + joined([freq[t]["at_common_cut"]["omega_R"]["median"] for t in TEMPS])
        + " from " + ", ".join(str(freq[t]["at_common_cut"]["n"]) for t in TEMPS)
        + r" directions. A common $\lambda$ threshold still yields different frequency distributions.",
        "",
        r"The fixed-scale conversion would make $\Omega\sqrt{\lambda}$ constant. "
        + "Its sample 10th–90th percentiles are "
        + ", ".join(f"{q['p10']:.3f}–{q['p90']:.3f}" for q in
                    [freq[t]["base"]["sqrt_lambda_times_omega_R"] for t in TEMPS])
        + r" in temperature order. This spread leaves open an approximate scaling at larger $\lambda$.",
        "",
        r"**Harmonic support.** For each direction we also sum $p_{im}=|\langle e_i,u_m\rangle|^2$ over the original mixed band. "
        + r"Its mean over selected directions is "
        + ", ".join(f"{100*freq[t]['base']['u_mean_shares'][1]:.1f}%" for t in TEMPS)
        + r" in temperature order. The fraction of the compliance $\lambda_m$ carried by harmonic mode $i$ is "
        + r"$p_{im}(\omega_i^2+\delta)/(\Omega_m^2+\delta)$, from the spectral expansion of $\mathcal A$. "
        + "The corresponding mean band fractions are "
        + ", ".join(f"{100*freq[t]['base']['lambda_mean_shares'][1]:.1f}%" for t in TEMPS)
        + r". The last retained harmonic frequency always exceeds $0.60$, and no renormalization to the computed modes is used. "
        + r"These spectral shares and the counts based on $\Omega$ answer different questions.",
        ""
    ])
    hi = [freq[t]["max_lambda30"] for t in TEMPS]
    rank = max(freq[t]["highest_rank"] for t in TEMPS)
    attempts = sum(freq[t]["rank30_at_cut"] for t in TEMPS)
    rank_note = ("All 30th eigenvalues were below the respective original cuts." if not attempts else
                 f"The 30th eigenvalue reached or exceeded the original cut in {attempts} "
                 + ("configuration." if attempts == 1 else "configurations."))
    delta = max(v["max_domega_R"] for v in rerun["solver"].values())
    out.append(r"**Numerical checks.** The maxima of $\lambda_{30}$ in this subset are "
               + joined(hi,4)
               + f". {rank_note} "
               + f"The largest rank used for the primary measurements was {rank}. "
               + r"Repeating sample 0 at each temperature with 45 bond and 160 harmonic modes and $\delta=10^{-10}$ "
               + r"instead of $10^{-8}$ leaves the selected counts unchanged. The largest absolute change in $\Omega$ by rank was "
               + f"{delta:.2g}.")
    out.extend(["",
        r"**Sample sensitivity.** Here we use the first $m$ seeds at each temperature and the original cuts. "
        r"The left triplet gives medians for $T_p=0.50,0.14,0.08$. "
        r"The right triplet gives the corresponding change in the harmonic fits of Sec. 3.2 between the two colder preparations. "
        r"Rows are nested.",
        "", r"| $m$ | Median $\Omega$ by preparation | $\hat\beta(0.08)-\hat\beta(0.14)$ for CR / PW / D |",
        "|---:|---:|---:|"])
    for row in rerun["nested_samples"]:
        medians = " / ".join(f"{row['by_tp'][t]['median']:.3f}" for t in TEMPS)
        delta = " / ".join(f"{row['delta_cold'][k]:+.2f}" for k in WEIGHTS).replace("-", "−")
        out.append(f"| {row['n_cfg']} | {medians} | {delta} |")
    return "\n".join(out)


def tables(doc):
    return {"subset-table":generate_window(doc["rerun"]),
            "frequency-table":generate_frequency(doc["rerun"])}


def updated_paper(text, doc):
    for name, block in tables(doc).items():
        left = f"<!-- {name} -->"
        right = f"<!-- end-{name} -->"
        if text.count(left) != 1 or text.count(right) != 1:
            raise ValueError("Missing or duplicate table markers")
        before, remainder = text.split(left)
        _, after = remainder.split(right)
        text = before + left + "\n\n" + block + "\n\n" + right + after
    return text


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--update", action="store_true", help="Replace the two marked sections in solution.md")
    options = parser.parse_args()
    data = json.loads((ROOT/"review_checks.json").read_text())
    if options.update:
        file = ROOT/"solution.md"
        file.write_text(updated_paper(file.read_text(), data))
    else:
        print("\n\n".join(tables(data).values()))

