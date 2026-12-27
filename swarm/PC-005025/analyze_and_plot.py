"""Rebuild the numerical summary, manuscript tables and figure from worker logs."""

import argparse
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction as F
import json
import math
import re
from statistics import median

from study import DATA, HERE, SIZES, OVERLAP, save
from replay import error_interval, accepted
from match import calibrated_mu
from verify import require

RUNS = DATA / "study"


def load(engine, N, rep=1):
    r = json.loads((RUNS / f"{engine}_{N:02d}_{rep}.json").read_text())
    require((r["N"], r["n"], r["engine"]) == (N, (N + 6) ** 2, engine), "run label")
    require(
        r["m"] == N * N and r["machine"]["threads"] == 1 and len(r["machine"]["affinity"]) == 1,
        "run parameters",
    )
    if engine in ("polar", "polar_loose", "field", "field_default"):
        require(
            r["cone"] == 2 * N * N + 1 and r["polar"] == engine.startswith("polar"),
            "compressed model",
        )
        require(
            r["merge"] == ("none" if engine == "field" else "clique_graph") and r["compact"],
            "chordal settings",
        )
        require(r["tol"] == (1e-4 if engine == "polar_loose" else 1e-6), "Clarabel tolerance")
    for clock in ("wall", "cpu"):
        require(
            math.isclose(r["total"][clock], r["solve"][clock] + r["verification"][clock]),
            "time components",
        )
    require(r["peak_mib"] >= r["solve_rss_mib"] >= r["import_rss_mib"], "RSS components")
    return r


def summarize(runs, R):
    """Component-wise medians, plus ranges. Rows must share the same certificate."""
    first = runs[0]
    require(
        all(r["cert"]["upper"] == first["cert"]["upper"] for r in runs),
        "different outputs in repetitions, inspect the individual records",
    )
    u = first["cert"]["upper"]
    lo, hi = error_interval(u, R)
    require(hi >= 0, "upper below verified lower")
    stats = dict(
        repetitions=len(runs),
        raw=first["raw"],
        upper=u,
        true_excess=[max(lo, 0.0), hi],
        passes_target=accepted(u, R),
        iters=first["iters"],
    )
    for key in (
        "tol",
        "mu_end",
        "factors",
        "gradients",
        "nnzH",
        "nnzL",
        "max_col",
        "cone",
        "merge",
        "raw_other",
    ):
        if key in first:
            stats[key] = first[key]
    if "history" in first:
        history = first["history"]
        stats["capped_stages"] = sum(s["stop"] == "cap" for s in history)
        stats["last_stage"] = history[-1]
    for name in ("cpu", "wall"):
        for section in ("solve", "verification", "total"):
            vals = [r[section][name] for r in runs]
            key = f"{section}_{name}_s"
            stats[key] = median(vals)
            if section == "total":
                stats[key + "_range"] = [min(vals), max(vals)]
    peaks = [r["peak_mib"] for r in runs]
    inc_peaks = [r["peak_mib"] - r["import_rss_mib"] for r in runs]
    stats.update(
        peak_mib=median(peaks),
        peak_range=[min(peaks), max(peaks)],
        incremental_peak_mib=median(inc_peaks),
    )
    return stats


def cone_counts(log):
    data = log.read_text()
    k = re.findall(r"cones \(total\)\s*=\s*(\d+)", data)
    n = re.findall(r"^(?:polar|field)\s+N=\s*(\d+)", data, re.M)
    require(len(n) == len(k) > 0, "incomplete model log")
    require(k == re.findall(r"PSDTriangle\s*=\s*(\d+)", data), "expected only PSD cones")
    return {int(i): int(j) for i, j in zip(n, k)}


def pair(c, s, R):
    # Bound the relative mismatch in excess using the same unknown p*.
    # |(s-p*)/(c-p*)-1| = |s-c|/(c-p*) <= |s-c|/(c-R*).
    a, b = F(c["upper"]), F(s["upper"])
    require(a > F(R["upper"]), "baseline too close to reference for a ratio")
    ratio = abs(a - b) / (a - F(R["upper"]))
    cap = float(ratio)
    if F(cap) < ratio:
        cap = math.nextafter(cap, math.inf)
    return dict(
        upper_difference=float(abs(a - b)),
        relative_mismatch_max=cap,
        CPU_ratio=c["total_cpu_s"] / s["total_cpu_s"],
        wall_ratio=c["total_wall_s"] / s["total_wall_s"],
        RSS_ratio=c["peak_mib"] / s["peak_mib"],
    )


def summary():
    archived = json.loads((DATA / "bench_results.json").read_text())["main_2d_ldos"]
    rd = {r["N"]: r for r in archived if r["solver"] == "rdlb_ldl"}
    cl = {r["N"]: r for r in archived if r["solver"].startswith("clarabel_chordal")}
    counts = {name: cone_counts(DATA / (name + ".log")) for name in ("field", "polar")}
    counts["polar"].update(cone_counts(DATA / "polar8.log"))
    rows = []
    for N in SIZES:
        ref = load("reference", N)
        R = ref["cert"]
        old = rd[N]
        require(old["rho_final"] == 500 and old["tol"] == 1.0e-4, "legacy data mismatch")
        require(old["rel_gap"] < 1e-4 and old["feas_all"] <= 1e-4, "legacy threshold")
        legacy = dict(
            d_cert=old["d_cert"],
            d_val=old["d_val"],
            reported_adjustment=old["d_cert"] - old["d_val"],
            internal_gap=old["rel_gap"],
            p=old["p_val"],
            residual=old["feas_all"],
            rho=old["rho_final"],
            excess=error_interval(old["d_cert"], R),
        )
        if N in cl:
            z = cl[N]
            legacy.update(
                clarabel_raw=z["obj_val"],
                clarabel_d_cert=z["d_cert"],
                clarabel_excess=error_interval(z["d_cert"], R),
                old_speedup=z["t_opt"] / old["t_total"],
                old_RSS_ratio=z["rss_mb"] / old["rss_mb"],
            )
        entry = dict(
            N=N,
            n=ref["n"],
            reference=dict(
                lower=R["lower"],
                upper=R["upper"],
                width=R["upper"] - R["lower"],
                cpu_s=ref["total"]["cpu"],
                wall_s=ref["total"]["wall"],
                peak_mib=ref["peak_mib"],
            ),
            archived=legacy,
        )
        reps = [2, 3, 4] if N <= 8 else [1, 2, 3]
        entry["sparse"] = summarize([load("sparse", N, i) for i in reps], R)
        require(entry["sparse"]["passes_target"], "fixed sparse schedule missed tolerance")
        entry["newton"] = summarize([load("newton", N, i) for i in (1, 2, 3)], R)
        require(entry["newton"]["passes_target"], "dense Newton missed tolerance")
        require(
            entry["newton"]["upper"] <= R["upper"]
            and entry["newton"]["upper"] < entry["sparse"]["upper"],
            "dense Newton bound ordering",
        )
        entry["newton_vs_sparse"] = dict(
            sparse_over_newton_CPU=entry["sparse"]["total_cpu_s"]
            / entry["newton"]["total_cpu_s"],
            sparse_over_newton_wall=entry["sparse"]["total_wall_s"]
            / entry["newton"]["total_wall_s"],
            newton_over_sparse_RSS=entry["newton"]["peak_mib"] / entry["sparse"]["peak_mib"],
        )
        entry["newton_floor"] = summarize([load("newton_floor", N, i) for i in (1, 2, 3)], R)
        require(entry["newton_floor"]["passes_target"], "matched-floor Newton missed tolerance")
        entry["newton_floor_vs_sparse"] = dict(
            sparse_over_newton_floor_CPU=entry["sparse"]["total_cpu_s"]
            / entry["newton_floor"]["total_cpu_s"],
            newton_floor_over_sparse_RSS=entry["newton_floor"]["peak_mib"]
            / entry["sparse"]["peak_mib"],
        )
        if N == 8:
            require(counts["polar"][N] == 1, "expected a dense N=8 baseline")
            entry["polar"] = summarize([load("polar", N, i) for i in reps], R)
            require(entry["polar"]["passes_target"], "N=8 true error")
            require(
                entry["newton"]["upper"] < entry["polar"]["upper"],
                "dense Newton tighter than N=8 polar",
            )
            entry["polar"]["cone_count"] = counts["polar"][N]
            entry["newton_vs_polar"] = dict(
                polar_over_newton_CPU=entry["polar"]["total_cpu_s"]
                / entry["newton"]["total_cpu_s"],
                polar_over_newton_wall=entry["polar"]["total_wall_s"]
                / entry["newton"]["total_wall_s"],
                polar_over_newton_RSS=entry["polar"]["peak_mib"] / entry["newton"]["peak_mib"],
            )
            entry["sparse_matched"] = summarize(
                [load("sparse_matched", N, i) for i in (1, 2, 3)], R
            )
            require(
                entry["sparse_matched"]["mu_end"] == calibrated_mu(RUNS, N), "N=8 calibration"
            )
            require(entry["sparse_matched"]["passes_target"], "N=8 match")
            for key in ("sparse_matched", "polar"):
                stats = entry[key]
                stats["with_reference_cpu_s"] = (
                    stats["total_cpu_s"] + entry["reference"]["cpu_s"]
                )
                stats["with_reference_peak_mib"] = max(
                    stats["peak_mib"], entry["reference"]["peak_mib"]
                )
            entry["fixed_pair"] = pair(entry["polar"], entry["sparse"], R)
            entry["matched_pair"] = pair(entry["polar"], entry["sparse_matched"], R)
            require(
                entry["matched_pair"]["relative_mismatch_max"] < 0.0028, "N=8 matched errors"
            )
        if N in OVERLAP:
            for key, idx in (("polar", reps), ("field", reps), ("sparse_matched", [1, 2, 3])):
                entry[key] = summarize([load(key, N, i) for i in idx], R)
                require(entry[key]["passes_target"], f"{key} missed tolerance N={N}")
                if key in counts:
                    entry[key]["cone_count"] = counts[key][N]
            require(
                entry["newton"]["upper"] < entry["polar"]["upper"]
                and entry["newton"]["upper"] < entry["field"]["upper"],
                "dense Newton tighter than Clarabel",
            )
            entry["newton_vs_polar"] = dict(
                polar_over_newton_CPU=entry["polar"]["total_cpu_s"]
                / entry["newton"]["total_cpu_s"],
                polar_over_newton_wall=entry["polar"]["total_wall_s"]
                / entry["newton"]["total_wall_s"],
                polar_over_newton_RSS=entry["polar"]["peak_mib"] / entry["newton"]["peak_mib"],
            )
            require(
                entry["sparse_matched"]["mu_end"] == calibrated_mu(RUNS, N), "check calibration"
            )
            # Optional cost of checking both sides from scratch in serial processes.
            for key in ("sparse_matched", "polar"):
                stats = entry[key]
                stats["with_reference_cpu_s"] = (
                    stats["total_cpu_s"] + entry["reference"]["cpu_s"]
                )
                stats["with_reference_peak_mib"] = max(
                    stats["peak_mib"], entry["reference"]["peak_mib"]
                )
            entry["fixed_pair"] = pair(entry["polar"], entry["sparse"], R)
            entry["matched_pair"] = pair(entry["polar"], entry["sparse_matched"], R)
            require(
                entry["matched_pair"]["relative_mismatch_max"] < 0.012,
                "matched error threshold",
            )
            require(
                entry["polar"]["cone_count"] == 1 and entry["field"]["cone_count"] > 1,
                "decomposition",
            )
            if N > 2:
                check_field = summarize(
                    [load("sparse_fieldmatched", N, i) for i in (1, 2, 3)], R
                )
                require(check_field["passes_target"], "field comparison missed tolerance")
                require(
                    check_field["mu_end"] == calibrated_mu(RUNS, N, "field"),
                    "field calibration",
                )
                entry["sparse_fieldmatched"] = check_field
                entry["field_pair"] = pair(entry["field"], check_field, R)
                require(
                    entry["field_pair"]["relative_mismatch_max"] < 0.042, "field error match"
                )
            if (RUNS / f"polar_loose_{N:02d}_1.json").exists():
                loose = load("polar_loose", N)
                if "upper" in loose["cert"]:
                    entry["polar_loose"] = summarize([loose], R)
                else:
                    entry["polar_loose"] = loose["cert"]
        rows.append(entry)
    return dict(
        criterion="U / reference.lower - 1 <= 1e-4",
        units="seconds, MiB",
        ratios=(
            "Clarabel divided by sparse for pair entries; newton_vs_sparse gives sparse/newton CPU "
            "and newton/sparse RSS; newton_vs_polar gives polar/newton CPU and RSS. All timings "
            "include the identical upper-bound check."
        ),
        runs=rows,
    )


def decimal_bound(x, up=True, places=10):
    return str(
        Decimal.from_float(x).quantize(
            Decimal(1).scaleb(-places), rounding=ROUND_CEILING if up else ROUND_FLOOR
        )
    )


def ceiling_sci(x):
    value = Decimal.from_float(x)
    rounded = value.quantize(Decimal(1).scaleb(value.adjusted() - 3), rounding=ROUND_CEILING)
    return f"{rounded:.3E}".replace("E", "e")


def percent_cap(x):
    return (
        str((Decimal.from_float(x) * 100).quantize(Decimal("0.01"), rounding=ROUND_CEILING))
        + "%"
    )


def table(header, rows):
    def line(a):
        return "| " + " | ".join(str(s) for s in a) + " |"

    return "\n".join([line(header), line(["---:"] * len(header))] + [line(r) for r in rows])


def comparison_row(N, c, t, p):
    return [
        N,
        f"{t['mu_end']:.4g}",
        decimal_bound(t["upper"]),
        ceiling_sci(c["true_excess"][1]),
        ceiling_sci(t["true_excess"][1]),
        percent_cap(p["relative_mismatch_max"]),
        f"{t['total_cpu_s']:.3f}",
        f"{t['total_wall_s']:.3f}",
        f"{t['peak_mib']:.1f}",
        f"{p['CPU_ratio']:.2f}",
        f"{p['RSS_ratio']:.2f}",
    ]


def tables(res):
    paired_header = [
        "$N$",
        "Final $\\mu$",
        "Sparse $U$",
        "Clarabel cap",
        "Sparse cap",
        "Mismatch cap",
        "CPU",
        "Wall",
        "MiB",
        "CPU ratio",
        "RSS ratio",
    ]
    fieldpairs = []
    old, fix, nw, nwf, cl, match, field, ref, loose = [], [], [], [], [], [], [], [], []
    for row in res["runs"]:
        N, n = row["N"], row["n"]
        r, s, d, df, a = (
            row["reference"],
            row["sparse"],
            row["newton"],
            row["newton_floor"],
            row["archived"],
        )
        ns, nfs = row["newton_vs_sparse"], row["newton_floor_vs_sparse"]
        interval = f"[{decimal_bound(r['lower'], False)}, {decimal_bound(r['upper'])}]"
        old.append(
            [
                N,
                n,
                interval,
                f"{a['d_cert']:.10f}",
                f"{a['internal_gap']:.3g}",
                f"{a['residual']:.3g}",
                f"{a['excess'][1]:.4g}",
            ]
        )
        ref.append([N, f"{r['cpu_s']:.3f}", f"{r['wall_s']:.3f}", f"{r['peak_mib']:.1f}"])
        fix.append(
            [
                N,
                s["nnzL"],
                s["iters"],
                decimal_bound(s["upper"]),
                ceiling_sci(s["true_excess"][1]),
                f"{s['total_cpu_s']:.3f}",
                f"{s['verification_cpu_s']:.3f}",
                f"{s['total_wall_s']:.3f}",
                f"{s['peak_mib']:.1f}",
            ]
        )
        nw.append(
            [
                N,
                d["iters"],
                decimal_bound(d["upper"]),
                ceiling_sci(d["true_excess"][1]),
                f"{d['total_cpu_s']:.3f}",
                f"{d['verification_cpu_s']:.3f}",
                f"{d['total_wall_s']:.3f}",
                f"{d['peak_mib']:.1f}",
                f"{ns['sparse_over_newton_CPU']:.2f}",
                f"{ns['newton_over_sparse_RSS']:.2f}",
            ]
        )
        nwf.append(
            [
                N,
                f"{df['mu_end']:.4g}",
                df["iters"],
                decimal_bound(df["upper"]),
                ceiling_sci(df["true_excess"][1]),
                f"{df['total_cpu_s']:.3f}",
                f"{df['peak_mib']:.1f}",
                f"{nfs['sparse_over_newton_floor_CPU']:.2f}",
                f"{nfs['newton_floor_over_sparse_RSS']:.2f}",
            ]
        )
        if "polar" not in row:
            continue
        c = row["polar"]
        cl.append(
            [
                N,
                c["cone"],
                f"{c['raw']:.10f}",
                decimal_bound(c["upper"]),
                ceiling_sci(c["true_excess"][1]),
                f"{c['total_cpu_s']:.3f}",
                f"{c['verification_cpu_s']:.3f}",
                f"{c['total_wall_s']:.3f}",
                f"{c['peak_mib']:.1f}",
            ]
        )
        if "matched_pair" in row:
            match.append(comparison_row(N, c, row["sparse_matched"], row["matched_pair"]))
        if N not in OVERLAP:
            continue
        f = row["field"]
        if "field_pair" in row:
            fieldpairs.append(
                comparison_row(N, f, row["sparse_fieldmatched"], row["field_pair"])
            )
        field.append(
            [
                N,
                f["cone_count"],
                decimal_bound(f["upper"]),
                ceiling_sci(f["true_excess"][1]),
                f"{f['total_cpu_s']:.3f}",
                f"{f['total_wall_s']:.3f}",
                f"{f['peak_mib']:.1f}",
            ]
        )
        if "polar_loose" in row:
            t = row["polar_loose"]
            if "upper" in t:
                loose.append(
                    [
                        N,
                        decimal_bound(t["upper"]),
                        ceiling_sci(t["true_excess"][1]),
                        "yes" if t["passes_target"] else "no",
                        f"{t['total_cpu_s']:.3f}",
                        f"{t['total_wall_s']:.3f}",
                        f"{t['peak_mib']:.1f}",
                    ]
                )
            else:
                loose.append([N, "—", "—", "no", "—", "—", "—"])
    return dict(
        old=table(
            [
                "$N$",
                "$n$",
                "SDP interval (outward)",
                "Posted bound",
                "Internal gap",
                "Residual",
                "Old excess",
            ],
            old,
        ),
        fixed=table(
            [
                "$N$",
                "nnz($L_f$)",
                "Steps",
                "Sparse $U$",
                "Excess cap",
                "CPU",
                "Check CPU",
                "Wall",
                "MiB",
            ],
            fix,
        ),
        newton=table(
            [
                "$N$",
                "Steps",
                "Newton $U$",
                "Excess cap",
                "CPU",
                "Check CPU",
                "Wall",
                "MiB",
                "Sparse/Newton CPU",
                "Newton/Sparse RSS",
            ],
            nw,
        ),
        newton_floor=table(
            [
                "$N$",
                "Final $\\mu$",
                "Steps",
                "Newton $U$",
                "Excess cap",
                "CPU",
                "MiB",
                "Sparse/Newton CPU",
                "Newton/Sparse RSS",
            ],
            nwf,
        ),
        polar=table(
            [
                "$N$",
                "PSD order",
                "Raw cost",
                "Clarabel $U$",
                "Excess cap",
                "CPU",
                "Check CPU",
                "Wall",
                "MiB",
            ],
            cl,
        ),
        matched=table(paired_header, match),
        fieldpairs=table(paired_header, fieldpairs),
        field=table(
            ["$N$", "PSD blocks", "Clarabel $U$", "Excess cap", "CPU", "Wall", "MiB"], field
        ),
        loose=table(["$N$", "Clarabel $U$", "Excess cap", "Pass", "CPU", "Wall", "MiB"], loose),
        ref=table(["$N$", "CPU", "Wall", "MiB"], ref),
    )


def insert_tables(s, fragments):
    for key, body in fragments.items():
        start, end = f"<!-- TABLE:{key} -->", f"<!-- END:{key} -->"
        require(s.count(start) == s.count(end) == 1 and s.index(start) < s.index(end), key)
        i, j = s.index(start) + len(start), s.index(end)
        s = s[:i] + "\n\n" + body + "\n\n" + s[j:]
    return s


def plot(res):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    from matplotlib.ticker import FuncFormatter

    rows = res["runs"]
    colors = {
        "newton": "#c97a00",
        "sparse": "#006c73",
        "polar": "#bb4725",
        "field": "#7558a1",
        "archived": "#6c7787",
    }
    markers = {
        "newton": "v",
        "sparse": "o",
        "polar": "s",
        "field": "^",
        "archived": "D",
    }
    plt.rcParams.update(
        {
            "axes.spines.top": False,
            "axes.spines.right": False,
            "font.size": 10,
            "axes.edgecolor": "#89919e",
            "text.color": "#182e41",
            "xtick.color": "#435365",
            "ytick.color": "#435365",
            "axes.labelcolor": "#263c52",
        }
    )
    fig = plt.figure(figsize=(12, 7.6), layout="constrained")
    fig.get_layout_engine().set(hspace=0.09, wspace=0.03)
    grid = fig.add_gridspec(2, 2, height_ratios=[1.06, 1])
    acc, time, ram = (
        fig.add_subplot(grid[0, :]),
        fig.add_subplot(grid[1, 0]),
        fig.add_subplot(grid[1, 1]),
    )
    for ax in (acc, time, ram):
        ax.set_axisbelow(True)
        ax.grid(which="major", axis="y", color="#e2e8ec", lw=0.9)
        ax.tick_params(length=0, pad=6)

    def draw(ax, x, y, k, label):
        ax.plot(
            x,
            y,
            marker=markers[k],
            c=colors[k],
            ms=6,
            lw=1.8,
            label=label,
            mfc="white" if k == "archived" else colors[k],
            mew=1.4,
        )

    index = np.arange(len(rows))
    acc.set_yscale("log")
    acc.axhline(1.0e-4, color="#985123", ls="--", lw=1.2)
    acc.text(
        0.99,
        1.35e-4,
        "Target  0.0001",
        ha="right",
        va="bottom",
        transform=acc.get_yaxis_transform(),
        fontsize=10,
        color="#985123",
    )
    draw(acc, index, [r["archived"]["excess"][1] for r in rows], "archived", "Posted, ρ = 500")
    draw(
        acc,
        index,
        [r["sparse"]["true_excess"][1] for r in rows],
        "sparse",
        "Sparse, exact elimination",
    )
    draw(
        acc,
        [i for i, r in enumerate(rows) if "polar" in r],
        [r["polar"]["true_excess"][1] for r in rows if "polar" in r],
        "polar",
        "Clarabel, polarization",
    )
    # Dense Newton N=2 excess cap is 2.22e-16 (below axis); plot N>=3 and annotate N=2.
    nw_idx = [i for i, r in enumerate(rows) if r["N"] >= 3]
    draw(
        acc,
        nw_idx,
        [rows[i]["newton"]["true_excess"][1] for i in nw_idx],
        "newton",
        "Dense Newton (reference.py)",
    )
    acc.annotate(
        "Dense Newton\nN=2: 2.2e-16",
        xy=(0, 1.05e-10),
        xytext=(0.18, 8.0e-10),
        fontsize=8.5,
        color=colors["newton"],
        arrowprops=dict(arrowstyle="->", color=colors["newton"], lw=1.1),
    )
    acc.set_xticks(index, [f"N = {r['N']}\n{r['n']} fields" for r in rows])
    acc.set_ylim(1.0e-10, 1.0e-3)
    acc.set_ylabel("Relative excess, upper endpoint")
    acc.set_title(
        "Objective error against verified SDP intervals", fontweight="bold", loc="left", pad=13
    )
    acc.legend(
        loc="center right",
        bbox_to_anchor=(0.995, 0.34),
        frameon=True,
        facecolor="white",
        framealpha=0.92,
        edgecolor="none",
        ncol=2,
        fontsize=9,
    )
    for ax, metric, title, unit in [
        (time, "total_cpu_s", "CPU time including the dual check", "Seconds"),
        (ram, "peak_mib", "Peak process memory", "MiB"),
    ]:
        for k, label in [
            ("newton", "Dense Newton (reference.py)"),
            ("sparse", "Sparse, fixed schedule"),
            ("polar", "Clarabel, polarization"),
            ("field", "Clarabel, field cliques"),
        ]:
            xs = [i for i, r in enumerate(rows) if k in r]
            draw(ax, xs, [rows[i][k][metric] for i in xs], k, label)
        ax.set_xticks(index, [f"{r['N']}" for r in rows])
        ax.set_title(title, fontweight="bold", loc="left", pad=10)
        ax.set_xlabel("Design side N")
        ax.set_ylabel(unit)
    time.set_yscale("log")
    time.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    time.set_ylim(0.01, 250)
    ram.set_yscale("log")
    ram.set_yticks([50, 100, 200, 500, 1000, 2000, 5000])
    ram.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ram.set_ylim(50, 5500)
    ram.legend(loc="upper left", frameon=False, fontsize=9)
    fig.savefig(HERE / "scaling_plots.png", dpi=170, facecolor="white", bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--check", action="store_true", help="compare saved tables and JSON without writing"
    )
    p.add_argument("--no-plot", action="store_true")
    args = p.parse_args()
    res = summary()
    dest = DATA / "scaling_summary.json"
    doc = HERE / "solution.md"
    updated = insert_tables(doc.read_text(), tables(res))
    if args.check:
        require(res == json.loads(dest.read_text()), "stale JSON summary")
        require(updated == doc.read_text(), "stale results table")
        print("Tables and JSON match the recorded runs.")
    else:
        save(dest, res)
        doc.write_text(updated)
        if not args.no_plot:
            plot(res)
        for name, fragment in tables(res).items():
            print(name, fragment, sep="\n")
