#!/usr/bin/env python3
"""Render and independently audit the finite-size tables for PC-007347.

No third-party packages or raw diagonalizations needed. Default is a read-only
check, including a fresh fit to every spin trajectory. --write replaces only
the marked tables. --data permits checking an independent JSON rerun.
"""
import argparse
import json
import math
from pathlib import Path
from statistics import median

HERE = Path(__file__).resolve().parent
ED = HERE / "ed_fss_summary.json"
SOLUTION = HERE / "solution.md"
OPS = ("B", "V1", "T4")
WINDOWS = {"loW_1_3": "[1,3]", "NohW_4_10": "[4,10]"}
PRED = {"S": 2.0, "y": 1.5, "s": 1.0}


def close(a, b, name):
    if not math.isclose(a, b, abs_tol=2e-12, rel_tol=2e-11):
        raise ValueError(f"{name}: {a} differs from {b}")


def weighted_fit(points, weighted=True):
    """Log WLS. For the ED estimates use relative errors and a scatter floor."""
    x = [math.log(L) for L, r, se in points]
    y = [math.log(abs(r)) for L, r, se in points]
    w = [max(se / abs(r), 1e-6) ** -2 if weighted else 1.0 for L, r, se in points]

    def mean(z):
        return math.fsum(a * b for a, b in zip(w, z)) / math.fsum(w)

    xm, ym = mean(x), mean(y)
    xx = math.fsum(a * (b - xm)**2 for a, b in zip(w, x))
    xy = math.fsum(a * (b - xm) * (c - ym) for a, b, c in zip(w, x, y))
    alpha = -xy / xx
    log_c = ym + alpha * xm
    rss = math.fsum(a * (c - log_c + alpha * b)**2 for a, b, c in zip(w, x, y))
    scale = rss / (len(points) - 2)
    if weighted:
        scale = max(1.0, scale)
    return dict(alpha=alpha, alpha_se=math.sqrt(scale / xx),
                prefactor=math.exp(log_c), n_pts=len(points))


def trajectory(rows, kind, target, minimum):
    """Use the same bracketing rule as the archived analysis, no extrapolation."""
    result = []
    for L in sorted({r["L"] for r in rows if r["L"] >= minimum}):
        ordered = sorted((r for r in rows if r["L"] == L), key=lambda r: r["S"])
        if kind == "S":
            result.extend((L, r["neg_GamS_geom"], r["neg_GamS_se"])
                          for r in ordered if r["S"] == target)
        else:
            s = target * (math.sqrt(L) if kind == "y" else L)
            for lo, hi in zip(ordered, ordered[1:]):
                if lo["S"] <= s <= hi["S"]:
                    t = (s - lo["S"]) / (hi["S"] - lo["S"])
                    v = (1-t) * lo["neg_GamS_geom"] + t * hi["neg_GamS_geom"]
                    e = math.hypot((1-t) * lo["neg_GamS_se"], t * hi["neg_GamS_se"])
                    result.append((L, v, e))
                    break
    return result


def expected_fits(rows):
    """Generate every eligible label to check that the stored set is exhaustive."""
    for kind, targets in (("S", sorted({r["S"] for r in rows})),
                          ("y", ("0.50", "0.67", "0.70")),
                          ("s", ("0.167", "0.200"))):
        for target in targets:
            for cutoff in ([14] if kind == "s" else [10, 16]):
                points = trajectory(rows, kind, float(target), cutoff)
                if len(points) >= 3:
                    tag = "" if cutoff == 10 else f"_L>={cutoff}"
                    yield f"fixed_{kind}={target}{tag}", kind, points


def audit(ed):
    groups = ed["kms_ds_nonzero"]
    expected = {f"{op}_b{b}_{win}" for op in OPS for b in (0.0, 0.1) for win in WINDOWS}
    if set(groups) != expected:
        raise ValueError("Unexpected or missing KMS groups: " + str(set(groups) ^ expected))
    records = []
    keys = set()
    for op in OPS:
        for beta in ("0.0", "0.1"):
            for window, w in WINDOWS.items():
                key = f"{op}_b{beta}_{window}"
                group = groups[key]
                rows = group["rows"]
                for row in rows:
                    L, S, R = row["L"], row["S"], row["neg_GamS_geom"]
                    pair = (key, L, S)
                    if pair in keys:
                        raise ValueError(f"Duplicate sector {pair}")
                    keys.add(pair)
                    close(row["bg_eff"] - row["ent_geom"] - row["cg_exact"], R, pair)
                    close(row["bg_eff"] - row["neg_Sig_FD1"], row["dBG_Noh"], pair)
                    close(S / math.sqrt(L), row["S_over_sqrtL"], pair)
                    close(R * L**2 / S, row["scaled_L2_over_S"], pair)
                    max_bins = 3 if window == "loW_1_3" else 7
                    if not (1 <= row["nW"] <= max_bins and row["neg_GamS_se"] > 0):
                        raise ValueError(f"Check frequency count or error for {pair}")
                fits = group["fits"]
                generated = list(expected_fits(rows))
                if {label for label, _, _ in generated} != set(fits):
                    raise ValueError(f"Fit coverage mismatch for {key}")
                for label, kind, points in generated:
                    f = fits[label]
                    for attr, val in weighted_fit(points).items():
                        close(val, f[attr], (key, label, attr))
                    sizes = tuple(p[0] for p in points)
                    records.append((op, beta, w, label, kind, sizes, f))
    for beta in ("0.0", "0.1"):
        d = ed["diagonal_eth"]["beta="+beta]
        for attr, fkey in (("dA_murthy","fit_dA"), ("T2_sqrtL","fit_T2_sqrtL"),
                           ("T2_S2","fit_T2_S2")):
            points = [(r["L"], r[attr], None) for r in d["rows"] if r["L"] >= 12]
            for field, value in weighted_fit(points, weighted=False).items():
                close(d[fkey][field], value, (beta, fkey, field))
    if len(keys) != 115 or len(records) != 88:
        raise ValueError("Expected the full L=10..20 archive")
    return records


def md_table(headings, rows):
    lines = [headings, ["---"] + ["---:"] * (len(headings) - 1), *rows]
    return "\n".join("| " + " | ".join(map(str, line)) + " |" for line in lines)


def pm(val, se, digits=4):
    return f"{val:.{digits}f} ± {se:.{digits}f}"


def other_tables(ed):
    """Diagonal, distribution and spin-preserving diagnostics in Part II."""
    diag, slopes = [], []
    for b in ("0.0", "0.1"):
        g = ed["diagonal_eth"][f"beta={b}"]
        for r in g["rows"]:
            L, a, t = r["L"], r["dA_murthy"], r["T2_sqrtL"]
            diag.append([b, L, f"{a:.6f}", f"{a*L:.4f}", f"{t:.6f}", f"{t*L:.4f}",
                         f"{r['T2_S2']:.6f}", f"{r['T2_L4']:.6f}"])
        f = [g[q] for q in ("fit_dA", "fit_T2_sqrtL", "fit_T2_S2")]
        slopes.append([b, *(pm(d["alpha"], d["alpha_se"], 3) for d in f)])
    yield "DIAGONAL", md_table(["β", "L", "ΔA", "LΔA", "T₂(√L)", "LT₂(√L)",
                                "T₂(2)", "T₂(⌊L/4⌋)"], diag)
    yield "DIAGFITS", md_table(["β", "ΔA", "T₂(√L)", "T₂(2)"], slopes)
    rmt = [[r["op"], r["S"], f"{r['D_k']:.1f}", f"{r['rescaled']:.4f}",
            pm(r["rmt_ratio"], r["rmt_ratio_se"], 3)]
           for r in ed["diagonal_eth"]["rmt_and_fluctuations"] if r["L"] == 20]
    yield "VARIANCE", md_table(["Op", "S", "Mean block size", "Rescaled spread",
                                "Variance ratio"], rmt)
    od = []
    for name, group in ed["offdiag_eth"].items():
        for r in group:
            if r["L"] != 20:
                continue
            ratio = r["Om_over_dE0"]
            od.append([name.split("_")[0], r["S"], r["Sp"], f"{r['N_pairs']:,}",
                       pm(r["Gamma_minus_pi2"], r["Gamma_se"]),
                       pm(r["kappa4"], r["kappa4_se"]),
                       "—" if ratio is None else f"{ratio:.5f}"])
    yield "OFFDIAGONAL", md_table(["Op", "S", "S′", "Pairs", "Γ − π/2", "κ₄",
                                  "Centroid / ΔE₀"], od)
    same = []
    keys = ("A_b0.0", "A_b0.1", "B_b0.0", "B_b0.1")
    for L in (14, 16, 18, 20):
        for regime in ("S=O(1)", "S~sqrt(L)", "S=L/4"):
            cells = []
            spins = []
            for key in keys:
                r, = (row for row in ed["kms_ds0"][key]
                      if row["L"] == L and row["regime"] == regime)
                b = float(key.split("_b")[1])
                close(r["abs_dbeta"], abs(r["beta_eff"]-b), (key, L, regime))
                cells.append(pm(L * (r["beta_eff"]-b), L*r["se"], 3))
                spins.append(r["S"])
            same.append([L, spins[0], spins[2], *cells])
    yield "SAME", md_table(["L", "S for A", "S for B", "A, β=0", "A, β=0.1",
                            "B, β=0", "B, β=0.1"], same)


def reconstructed(entry, omegas):
    """Average over eligible centers within momentum, then over momenta."""
    from statistics import fmean, pstdev
    vals = []
    for p in range(entry["L"]//2 - 1):
        block = []
        for center in entry["centers"]:
            if center["omega"] not in omegas:
                continue
            if min(center["counts"]) < 10:
                if "entropy" in center:
                    raise ValueError("Invalid bin retained")
                continue
            estimate = center["effective_by_momentum"][p]
            if estimate is not None:
                block.append(estimate - center["entropy"] - entry["cg"])
        if block:
            vals.append(fmean(block))
    if len(vals) < 2:
        raise ValueError("Too few momenta")
    return fmean(vals), pstdev(vals) / math.sqrt(len(vals))


def sensitivity_tables(ed, checks):
    matched = []
    for L in ed["Ls"]:
        cells = []
        for b in (0.0, 0.1):
            r, = (v for v in checks["matched_energy"] if v["L"] == L and v["beta"] == b)
            g = ed["diagonal_eth"][f"beta={b}"]["rows"]
            orig, = (v for v in g if v["L"] == L)
            close(r["E_mix"], r["E_singlet_matched"], "matching")
            close(abs(r["A_mix"]-r["A_singlet_common_beta"]), orig["dA_murthy"], "original dA")
            cells += [f"{r['beta_singlet']:.5f}", f"{L*abs(r['A_mix']-r['A_singlet_matched']):.4f}"]
        matched.append([L, *cells])
    yield "MATCH", md_table(["L", "β₀ at β=0", "LΔA matched", "β₀ at β=0.1",
                             "LΔA matched"], matched)

    sectors, fit_pairs = {}, {}
    for b in ("0.0", "0.1"):
        group = ed["kms_ds_nonzero"][f"B_b{b}_loW_1_3"]
        inp = checks["low_window_B"][b]
        keys = {(r["L"], r["S"]) for r in group["rows"]}
        if len(inp) != len(keys) or {(r["L"], r["S"]) for r in inp} != keys:
            raise ValueError("Missing or duplicate B coverage check")
        new_rows = []
        for r in inp:
            L, S = r["L"], r["S"]
            orig, = (a for a in group["rows"] if (a["L"], a["S"]) == (L, S))
            close(r["cg"], orig["cg_exact"], "CG check")
            q = [min(c["counts"]) for c in r["centers"]]
            if sum(m >= 10 for m in q) != orig["nW"] or [c["omega"] for c in r["centers"]] != [1,2,3]:
                raise ValueError("Inconsistent coverage")
            v, e = reconstructed(r, [1, 2, 3])
            for value, field in [(v, "neg_GamS_geom"), (e, "neg_GamS_se")]:
                if abs(value-orig[field]) > 1e-7:
                    raise ValueError(f"Different B residual at {b}, {L}, {S}")
            v1, e1 = reconstructed(r, [1])
            sectors.setdefault((L, S), []).extend([", ".join(map(str, q)), pm(L*L*v1/S, L*L*e1/S, 2)])
            new_rows.append(dict(L=L, S=S, neg_GamS_geom=v1, neg_GamS_se=e1))
        for label, kind, points in expected_fits(new_rows):
            if label.endswith("_L>=16"):  # identical three sizes for B
                continue
            row = fit_pairs.setdefault(label, [f"`{label}`", f"{PRED[kind]:g}"])
            for f in (group["fits"][label], weighted_fit(points)):
                row.append(pm(f["alpha"], f["alpha_se"], 3))
    yield "CENTERS", md_table(["L", "S", "Minima, β=0", "Q₁, β=0", "Minima, β=0.1", "Q₁, β=0.1"],
                              [[L, S, *cells] for (L, S), cells in sorted(sectors.items())])
    yield "COMMON", md_table(["Trajectory", "Prediction", "[1,3], β=0", "Ω=1, β=0",
                              "[1,3], β=0.1", "Ω=1, β=0.1"], list(fit_pairs.values()))


def tables(ed, records):
    yield from other_tables(ed)
    groups = ed["kms_ds_nonzero"]
    table_a, table_b, table_c = [], [], []
    for op in OPS:
        for beta in ("0.0", "0.1"):
            for win, w in WINDOWS.items():
                for r in groups[f"{op}_b{beta}_{win}"]["rows"]:
                    L, S = r["L"], r["S"]
                    R, err = r["neg_GamS_geom"], r["neg_GamS_se"]
                    if op == "T4" and beta == "0.1":
                        table_a.append([w, L, S, r["nW"], pm(r["bg_eff"], r["bg_se"]),
                                        *(f"{r[f]:.4f}" for f in ["bg_mean_of_log", "neg_Sig_FD1",
                                                                  "ent_geom", "cg_exact", "dBG_Noh"]),
                                        pm(R, err)])
                    table_b.append([op, beta, w, L, S, f"{S/L:.4f}",
                                    f"{r['S_over_sqrtL']:.3f}", r["nW"], pm(R, err),
                                    pm(r["scaled_L2_over_S"], L*L/S * err, 2)])
    seen = set()
    for op, beta, w, label, kind, sizes, f in records:
        ident = (op, beta, w, label.split("_L>=")[0], sizes)
        repeated = " †" if ident in seen else ""
        seen.add(ident)
        table_c.append([op, beta, w, f"`{label}`{repeated}",
                        ", ".join(map(str, sizes)), f["n_pts"], f"{PRED[kind]:g}",
                        pm(f["alpha"], f["alpha_se"], 3)])
    yield "A", md_table(["Window", "L", "S", "nW", "Effective", "Mean of logs",
                         "FD1", "Geometric", "CG", "Effective − FD1", "R"], table_a)
    yield "B", md_table(["Op", "β", "Window", "L", "S", "S/L", "S/√L", "nW", "R", "Q"], table_b)
    yield "C", md_table(["Op", "β", "Window", "Fit key", "Sizes", "n", "Predicted α",
                         "Fitted α ± SE"], table_c)


def summary_table(records):
    """README statistics use all stored labels, including duplicate fits."""
    rows = []
    for kind, description in [("S", "Fixed S"), ("y", "Fixed S/√L"),
                              ("s", "Fixed S/L"), ("all", "All")]:
        entries = [r for r in records if kind == "all" or r[4] == kind]
        unique = {(op, b, w, key.split("_L>=")[0], Ls) for op,b,w,key,_,Ls,_ in entries}
        exps = [r[-1]["alpha"] for r in entries]
        ses = [r[-1]["alpha_se"] for r in entries]
        rows.append([description, len(entries), len(unique),
                     f"{min(exps):.3f} to {max(exps):.3f}", f"{min(ses):.3f}",
                     f"{median(ses):.3f}", f"{max(ses):.3f}"])
    return md_table(["Trajectory", "Labels", "Distinct fits", "Range of α",
                     "Min SE", "Median SE", "Max SE"], rows)


def markup(path, blocks, write):
    text = path.read_text(encoding="utf-8")
    for tag, table in blocks:
        start, end = f"<!-- BEGIN TABLE {tag} -->", f"<!-- END TABLE {tag} -->"
        if text.count(start) != 1 or text.count(end) != 1:
            raise ValueError(f"Missing markers for Table {tag}")
        before, after = text.split(start)
        current, after = after.split(end)
        if not write and current.strip() != table:
            raise ValueError(f"Table {tag} is stale. Check the source or run with --write.")
        text = before + start + "\n\n" + table + "\n\n" + end + after
    if write:
        path.write_text(text, encoding="utf-8")


def stats(ed, records):
    distinct = {}
    for op, beta, w, label, kind, sizes, f in records:
        identity = (op, beta, w, label.split("_L>=")[0], sizes)
        distinct[identity] = (op, beta, w, label, kind, sizes, f)
    for name, subset in (("Archive", records), ("Distinct", list(distinct.values()))):
        for kind in ["all", "S", "y", "s"]:
            fits = [row[-1] for row in subset if kind == "all" or row[4] == kind]
            a = [f["alpha"] for f in fits]
            e = [f["alpha_se"] for f in fits]
            print(f"{name} ({kind}): n={len(a)}, 3 sizes={sum(f['n_pts']==3 for f in fits)}, "
                  f"alpha={min(a):.6f}..{max(a):.6f}, SE min/median/max="
                  f"{min(e):.6f}/{median(e):.6f}/{max(e):.6f}, "
                  f"alpha>0.5: {sum(v > .5 for v in a)}, "
                  f"alpha-2*SE>0.5: {sum(v-2*s > .5 for v,s in zip(a,e))}")
    for key in ["B_b0.0_loW_1_3", "B_b0.1_loW_1_3"]:
        rows = ed["kms_ds_nonzero"][key]["rows"]
        print(key)
        for desc, cond in [("S/L <= 1/6", lambda r: 6*r["S"] <= r["L"]),
                           ("all", lambda r: True)]:
            vals = [r["scaled_L2_over_S"] for r in rows if cond(r)]
            print(f"  {desc}: {len(vals)} values, {min(vals):.6f}..{max(vals):.6f}")


def compare_archive(ed):
    """Check all KMS entries on a rerun before comparing rounded Markdown."""
    archive = json.loads(ED.read_text(encoding="utf-8"))["kms_ds_nonzero"]
    maxima = {"neg_GamS_geom": 0., "neg_GamS_se": 0., "scaled_L2_over_S": 0.,
              "alpha": 0., "alpha_se": 0.}
    for key, rerun in ed["kms_ds_nonzero"].items():
        source = archive[key]
        for section in ("rows", "fits"):
            if section == "rows":
                old = {(r["L"], r["S"]): r for r in source[section]}
                new = {(r["L"], r["S"]): r for r in rerun[section]}
            else:
                old, new = source[section], rerun[section]
            if set(old) != set(new):
                raise ValueError(f"Different {section} in {key}")
            for item, expected in old.items():
                actual = new[item]
                if set(expected) != set(actual):
                    raise ValueError(f"Different fields in {key} {item}")
                for field, val in expected.items():
                    diff = abs(actual[field]-val)
                    if field in maxima:
                        maxima[field] = max(maxima[field], diff)
                    if not math.isclose(actual[field], val, rel_tol=1e-5, abs_tol=1e-7):
                        raise ValueError(f"Rerun differs in {key} {item} {field}: {actual[field]} vs {val}")
    print("Maximum differences from archived KMS results:")
    for key, val in maxima.items():
        print(f"  {key}: {val:.6g}")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=ED)
    p.add_argument("--checks", type=Path, default=HERE / "review_checks.json",
                   help="Matched-energy and frequency support data")
    p.add_argument("--write", action="store_true", help="regenerate marked solution and README tables")
    p.add_argument("--numbers-only", action="store_true", help="audit numbers without matching Markdown")
    args = p.parse_args()
    ed = json.loads(args.data.read_text(encoding="utf-8"))
    records = audit(ed)
    if args.data.resolve() != ED.resolve():
        compare_archive(ed)
    stats(ed, records)
    checks = json.loads(args.checks.read_text(encoding="utf-8"))
    extra = list(sensitivity_tables(ed, checks))
    if not args.numbers_only:
        markup(SOLUTION, [*tables(ed, records), *extra], args.write)
        markup(HERE/"README.md", [("SUMMARY", summary_table(records))], args.write)
        print("Updated tables." if args.write else "Part II and README tables match the archived data.")
    print("Verified 115 KMS rows, 88 KMS fits, 6 diagonal fits.")
    print("Checked 12 energy matches and reconstructed 18 low-window B residuals.")


if __name__ == "__main__":
    main()
