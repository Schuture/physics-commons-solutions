#!/usr/bin/env python3
"""Check the posted aggregate data and rebuild the tables used in the revision.

Uses Python's standard library. This is separate from refitting individual modes.
Run "python3 audit.py" to check, or "python3 audit.py --write" to replace the
derived review_tables.md. Neither command changes the archived inputs.
"""
import argparse
import csv
import json
import math
from pathlib import Path
from statistics import mean

from simulate import grid

BASE = Path(__file__).resolve().parent
LOW, MID, HEAD = "0.02_0.06wD", "0.03_0.08wD", "0.05_0.12wD"
DZ_TAGS = ("0.005_0.02dZ", "0.01_0.03dZ", "0.02_0.05dZ", "0.03_0.08dZ", "0.05_0.15dZ")
PAIRS = (("0.05_0.15dZ", 1e-5, 1e-3), ("0.03_0.08dZ", 1e-4, 1e-2))


def require(ok, message):
    if not ok:
        raise ValueError(message)


def close(observed, expected, message, tol=2e-10):
    if expected is None:
        require(observed in ("", None), message)
    else:
        require(math.isclose(float(observed), expected, rel_tol=tol, abs_tol=tol),
                f"{message} ({observed} vs {expected})")


def frequencies(N, phi, K, G):
    """Scales use the original total N and the retained-run means."""
    volume = (N * math.pi * (1 + 1.4**3) / 12) / phi
    rho = N / volume
    cT = math.sqrt(G / rho)
    cL = math.sqrt((K + 4*G/3) / rho)
    cD = (3 / (2*cT**-3 + cL**-3))**(1/3)
    return cD*(6*math.pi**2*rho)**(1/3), 2*math.pi*cT/volume**(1/3)


def logfit(rows, field):
    x = [math.log(r["p"]) for r in rows]
    y = [math.log(r[field]) for r in rows]
    mx, my = mean(x), mean(y)
    beta = sum((a-mx)*(b-my) for a, b in zip(x, y)) / sum((a-mx)**2 for a in x)
    rss = sum((b-my-beta*(a-mx))**2 for a, b in zip(x, y))
    return {"beta": beta, "pref": math.exp(my-beta*mx),
            "R2": 1 - rss/sum((b-my)**2 for b in y)}


def cumulative_counts(r):
    # F_all_06_over_u5 is the fraction of the full nontrivial spectrum
    # through 0.06 wD, divided by 0.06**5. Undo both normalizations.
    M = 3*r["n_stable"]*(r["N"]*(1-r["f_rattler"])-1)
    through_06 = M*r["F_all_06_over_u5"]*0.06**5
    for value in (M, through_06):
        require(abs(value-round(value)) < 1e-6, r["label"]+" non-integral count")
    below_02 = round(through_06)-r["fits"][LOW]["n"]
    require(0 <= below_02 <= round(through_06) <= round(M), r["label"]+" invalid counts")
    return round(M), round(through_06), below_02


def check_inputs(data):
    runs = data["runs"]
    keyed = {(r["N"], r["p_target"]): r for r in runs}
    with (BASE / "summary_table.csv").open(newline="", encoding="utf-8") as src:
        rows = list(csv.DictReader(src))
    require(len(rows) == len(keyed) == len(runs) == 15, "Duplicate or missing run")
    design = grid()
    require(set(design) == {r["label"] for r in runs}, "Run grid labels differ")
    csv_rows = {row["label"]: row for row in rows}
    require(set(csv_rows) == {r["label"] for r in runs}, "CSV labels differ")
    for r in runs:
        name = r["label"]
        row = csv_rows[name]
        require(int(design[name]["N"]) == r["N"]
                and float(design[name]["p_target"]) == r["p_target"]
                and int(design[name]["attempts"]) >= r["n_total"], name+" grid")
        # Check every number also given in the original flat table.
        values = {k: v for k, v in r.items() if k in row and k != "label"}
        for tag in (LOW, MID, HEAD):
            fit = r["fits"][tag]
            suffix = tag[:-2].replace("0.", "")
            for k in ("n", "s", "se"):
                values[f"{k}_{suffix}"] = fit[k]
        bond = r.get("bond") or {}
        values["s_bond_q70"] = bond.get("s_bond_q70_q995")
        for key in ("q50", "q90", "q99"):
            values["bond_"+key] = bond.get(key)
        require(set(values) == set(row)-{"label"}, "Unexpected columns")
        for key, value in values.items():
            close(row[key], value, f"{name} / {key}")
        require(0 < r["n_stable"] <= r["n_total"], name)
        require(abs(r["p"]/r["p_target"] - 1) < 0.005, name)
        require(r["fnorm_max"] <= 1e-12, name)
        wD, w1 = frequencies(r["N"], r["phi"], r["K"], r["G"])
        for key, expected in (("w1", w1), ("wD", wD), ("w1_over_wD", w1/wD),
                              ("w1_over_dZ", w1/r["dZ"]),
                              ("med_npr_02_06", r["N"]*r["med_pr_02_06"])):
            close(r[key], expected, f"{name} / {key}")
        require(0.12 < min(w1/wD, r["wc_over_wD"]), name + " headline coverage")
        cumulative_counts(r)
        for f in r["fits"].values():
            for field in ("n_pr_le_0.10", "n_npr_le_50"):
                require(0 <= f[field] <= f["n"], name + " " + field)
        for tag, f in r["wstar_fits"].items():
            require(tag in DZ_TAGS, tag)
            upper = float(tag[:-2].split("_")[1])*r["dZ"]
            require(upper < min(w1, r["wc_over_wD"]*wD), name + " " + tag)
        require(r["fits"][HEAD]["n"] >= 15 and r["fits"][HEAD]["se"] > 0, name)
    for N in (256, 512, 1024):
        group = sorted((r for r in runs if r["N"] == N), key=lambda r: r["p_target"])
        estimates = [r["fits"][HEAD]["s"] for r in group]
        require(all(a < b for a, b in zip(estimates, estimates[1:])), f"Ordering at {N}")
        if N == 1024:
            continue
        small = [r for r in group if r["p_target"] <= 1e-2]
        ref = data["scaling_fits"][f"N{N}_p_le_1e-2"]
        for key in ("G", "dZ"):
            for stat, value in logfit(small, key).items():
                close(ref[stat+"_"+key], value, f"N{N} / {key} / {stat}")
    return keyed


def estimate(f):
    return "—" if f["s"] is None else f"{f['s']:.2f} ± {f['se']:.2f}"


def selected(f):
    m, n = f["n_npr_le_50"], f["n"]
    return f"{m}/{n} ({100*m/n:.1f}%)"


def contrast(a, b):
    return a["s"] - b["s"], math.hypot(a["se"], b["se"])


def render(data):
    keyed = check_inputs(data)
    rows = [keyed[k] for k in sorted(keyed, key=lambda key: (key[0], -key[1]))]
    attempts = sum(int(d["attempts"]) for d in grid().values())
    kept = sum(r["n_stable"] for r in rows)
    total = sum(r["n_total"] for r in rows)
    out = [
        "# Window and participation checks on the archived data",
        "",
        f"Generated by `audit.py` from `summary.json`, cross-checked against `summary_table.csv`. "
        f"The reconstructed grid specifies {attempts:,} attempts. The archive reports {kept:,} retained packings among {total:,} configurations with recorded stability tests. "
        "Each row pools modes within a size and target pressure. The ± entries are the reported "
        "configuration-bootstrap standard errors. A dash indicates an unreported fit.",
        "",
        "## A. All-mode estimates and window position",
        "",
        "H denotes [0.05, 0.12] in ω/ω_D and L denotes [0.02, 0.06]. "
        "The two limits in the last column are 0.05 and 0.12 times ω_D/ΔZ. "
        "ω₁ is the nominal elastic frequency. The coverage column uses the minimum across "
        "packings of the highest recorded mode frequency, divided by ω_D.",
        "",
        "| N | p | Retained / tested | s(H) | s(L) | ω₁/ω_D | Coverage | H in ω/ΔZ |",
        "|---:|---:|---:|---:|---:|---:|---:|---:|"
    ]
    for r in rows:
        k = r["wD"]/r["dZ"]
        out.append(f"| {r['N']} | {r['p_target']:g} | {r['n_stable']}/{r['n_total']} | "
                   f"{estimate(r['fits'][HEAD])} | {estimate(r['fits'][LOW])} | "
                   f"{r['w1_over_wD']:.3f} | {r['wc_over_wD']:.3f} | [{.05*k:.4f}, {.12*k:.4f}] |")
    out += ["", "## B. Comparing like windows in ω/ΔZ", "",
            "The two pressure pairs in the review are shown at each size with both fits. "
            "Differences use unrounded estimates at lower minus higher pressure. Their uncertainty "
            "uses the root sum of squared standard errors for independent runs. "
            "The two comparisons at a given size are descriptive checks.",
            "",
            "| N | Window | p low | s low (n) | p high | s high (n) | Difference ± SE |",
            "|---:|:---|---:|---:|---:|---:|---:|"]
    for N in sorted({r["N"] for r in rows}):
        for tag, p, q in PAIRS:
            a = keyed.get((N, p), {}).get("wstar_fits", {}).get(tag)
            b = keyed.get((N, q), {}).get("wstar_fits", {}).get(tag)
            if not (a and b):
                continue
            diff, err = contrast(a, b)
            out.append(f"| {N} | [{tag[:-2].replace('_', ', ')}] | {p:g} | "
                       f"{estimate(a)} ({a['n']:,}) | {q:g} | {estimate(b)} ({b['n']:,}) | "
                       f"{diff:.2f} ± {err:.2f} |")
    out += ["", "### The same intervals relative to the nominal first sound frequency", "",
            "Multiply each endpoint by ΔZ/ω₁ for that run. No band width is assumed.",
            "", "| N | Window in ω/ΔZ | p low | ω/ω₁ at p low | p high | ω/ω₁ at p high |",
            "|---:|---:|---:|---:|---:|---:|"]
    for N in (256, 512):
        for tag, p, q in PAIRS:
            a, b = map(float, tag[:-2].split("_"))
            ratios = [keyed[N, target]["w1_over_dZ"] for target in (p, q)]
            out.append(f"| {N} | [{a:g}, {b:g}] | {p:g} | [{a/ratios[0]:.3f}, {b/ratios[0]:.3f}] "
                       f"| {q:g} | [{a/ratios[1]:.3f}, {b/ratios[1]:.3f}] |")
    out += ["", "### All archived fits in these coordinates", "",
            "The columns report s ± SE (mode count). A missing entry does not imply zero density.",
            "", "| N | p | " + " | ".join("["+t[:-2].replace("_", ", ")+"]" for t in DZ_TAGS) + " |",
            "|---:|---:|" + "---:|"*len(DZ_TAGS)]
    for r in rows:
        entries = []
        for tag in DZ_TAGS:
            f = r["wstar_fits"].get(tag)
            entries.append(f"{estimate(f)} ({f['n']:,})" if f else "—")
        out.append(f"| {r['N']} | {r['p_target']:g} | " + " | ".join(entries) + " |")
    out += ["", "## C. Participation in each actual window", "",
            "Each fraction counts modes passing the indicated cut among **all modes in the same "
            "window**. Only the L median is present in the archive. The two windows overlap. "
            "The N in N·PR is the original particle count even though PR is evaluated on non-rattlers.",
            "",
            "| N | p | H with N·PR ≤ 50 | H with PR ≤ 0.10 | L with N·PR ≤ 50 | Median N·PR in L |",
            "|---:|---:|---:|---:|---:|---:|"]
    for r in rows:
        f, low = r["fits"][HEAD], r["fits"][LOW]
        out.append(f"| {r['N']} | {r['p_target']:g} | {selected(f)} | "
                   f"{f['n_pr_le_0.10']}/{f['n']} | {selected(low)} | {r['med_npr_02_06']:.1f} |")
    out += ["", "## D. Scale check", "",
            "Least-squares slopes of log run means against log measured pressure for the four "
            "lowest target pressures from 10⁻⁵ to 10⁻². These are checks of the window motion "
            "over the sampled range.", "",
            "| N | ΔZ | G | ω_D | ω_D/ΔZ |", "|---:|---:|---:|---:|---:|"]
    for N in (256, 512):
        small = [r for r in rows if r["N"] == N and r["p_target"] <= 1e-2]
        z, g, d = (logfit(small, k)["beta"] for k in ("dZ", "G", "wD"))
        out.append(f"| {N} | {z:.3f} | {g:.3f} | {d:.3f} | {d-z:.3f} |")
    out += ["", "## E. An upper bound on the number of modes deep in the tail", "",
            "M = 3 × retained packings × [N(1 − mean rattler fraction) − 1] counts all "
            "nontranslational degrees of freedom. Multiply M by 0.06⁵ and by "
            "`F_all_06_over_u5` to recover the inclusive count through u = 0.06. "
            "Both numbers are within 10⁻⁶ of integers. Subtract the inclusive L count "
            "to obtain the count below 0.02. In every row here 0.03 ΔZ/ω_D < 0.02, "
            "so the final column bounds the number of modes through 0.03 ΔZ, before any other cuts. "
            "This uses the original exploratory limit of 0.03 in ω/ΔZ, with no calibration to ω_*.",
            "", "| N | p | 0.03 ΔZ/ω_D | M | u ≤ 0.06 | 0.02 ≤ u ≤ 0.06 | u < 0.02 |",
            "|---:|---:|---:|---:|---:|---:|---:|"]
    for r in rows:
        if r["p_target"] > 1e-4:
            continue
        M, through, below = cumulative_counts(r)
        upper = 0.03*r["dZ"]/r["wD"]
        require(upper < 0.02, r["label"]+" bound does not apply")
        out.append(f"| {r['N']} | {r['p_target']:g} | {upper:.5f} | {M:,} | "
                   f"{through} | {r['fits'][LOW]['n']} | {below} |")
    out += ["", "## F. Ordinary-glass reference values", "",
            "The original `ordinary_glass_ref` block gives the following PC-011574 aggregate "
            "estimates. These use the narrower [0.05, 0.10] Debye interval. "
            "The ordinary-glass modes were not reanalyzed here.",
            "", "| Reference | N | s ± SE |", "|:---|---:|---:|"]
    for key, ref in data["ordinary_glass_ref"].items():
        out.append(f"| `{key}` | {ref['N']} | {ref['s_gen_05_10']:.2f} ± {ref['se_gen_05_10']:.2f} |")
    return "\n".join(out)+"\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate review_tables.md")
    args = parser.parse_args()
    data = json.loads((BASE/"summary.json").read_text(encoding="utf-8"))
    table = render(data)
    dest = BASE/"review_tables.md"
    if args.write:
        dest.write_text(table, encoding="utf-8")
    require(dest.read_text(encoding="utf-8") == table, "review_tables.md is stale")
    print(f"Verified {len(data['runs'])} archived runs, CSV fields, elastic scales and review_tables.md.")


if __name__ == "__main__":
    main()
