"""Generate the manuscript tabular material and descriptive summaries."""
import csv
import numpy as np
from figures import CLOSED, INFO, ROOT, read, subset, mean


def write_csv(name, rows):
    with (ROOT/"data"/(name+".csv")).open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def typeset(name, headings, rows, split=None, grouping=None):
    path = ROOT/"tables"
    path.mkdir(exist_ok=True)
    with (path/(name+".tex")).open("w") as f:
        print(r"\begin{tabular}{@{}"+"r"*len(headings)+r"@{}}", file=f)
        print(r"\toprule", file=f)
        if grouping:
            print(grouping, file=f)
        print(" & ".join(headings)+r"\\", file=f)
        print(r"\midrule", file=f)
        for i, row in enumerate(rows):
            if i == split:
                print(r"\midrule", file=f)
            assert len(row) == len(headings)
            print(" & ".join(row)+r"\\", file=f)
        print(r"\bottomrule", file=f)
        print(r"\end{tabular}", file=f)


def s(x):
    return f"{x:.4f}"


def sci(x):
    a, e = f"{x:.1e}".split("e")
    return "$"+a+r"\times10^{"+str(int(e))+"}$" if x else "0"


def seconds(x):
    if x < 1000:
        return f"{x:.3g}"
    a, e = f"{x:.2e}".split("e")
    return "$"+a+r"\times10^{"+str(int(e))+"}$"


def upper(x):
    if not x:
        return "0"
    unit = 10.**(np.floor(np.log10(x))-1)
    return sci(np.ceil(np.nextafter(x/unit, np.inf))*unit)


def summary():
    stats, table = [], []
    for name, points, sizes, degrees in [
            ("closed", CLOSED, range(4, 17, 2), [0, 2, 3]),
            ("info", INFO, range(6, 15, 2), [0, 2, 4])]:
        data = read(name)
        for a, nu in points:
            for m in sizes:
                sel = subset(data, m=m, alpha=a, nu=nu)
                assert len(sel) == len(degrees)*6
                k = int(sel[0]["k"])
                row = [str(m), str(k), f"{a:g}", f"{nu:g}",
                       s(mean(sel, "c1_joint")), s(mean(sel, "independent"))]
                for d in degrees:
                    group = subset(sel, degree=d)
                    assert sorted(x["rep"] for x in group) == list(range(6))
                    row.append(s(mean(group, "joint")))
                    stats.append(dict(branch=name, m=m, alpha=a, nu=nu, k=k, degree=d,
                                      N=int(group[0]["N"]), circuits=len(group),
                                      joint=mean(group, "joint"), click=mean(group, "click"),
                                      min_joint=min(r["joint"] for r in group),
                                      max_joint=max(r["joint"] for r in group),
                                      min_click=min(r["click"] for r in group),
                                      max_click=max(r["click"] for r in group),
                                      c1_joint=mean(group, "c1_joint"), c1_click=mean(group, "c1_click"),
                                      independent=mean(group, "independent"),
                                      tail=mean(group, "tail"), ref_l1=max(r["ref_l1"] for r in group)))
                row += [s(mean(group, "click")), sci(mean(group, "tail"))]
                if m == max(sizes):
                    table.append(row)
    typeset("overview", ["$m$", "$k$", r"$\alpha$", r"$\nu$", r"C1$_J$", r"Ind$_S$",
                         r"$0_J$", r"$2_J$", r"$d_J$", r"$d_S$", "Tail"], table, split=4)
    write_csv("summary", stats)


def ablation():
    fitted = read("info")
    fixed = read("fixed")
    out = []
    for a, v in INFO:
        for m in [8, 10, 12]:
            g = subset(fixed, m=m, alpha=a, nu=v, degree=4)
            if not g:
                continue
            h = subset(fitted, m=m, alpha=a, nu=v, degree=4)
            assert len(h) == len(g) == 6
            out.append([f"{m}", f"{a:g}", f"{v:g}", s(mean(h, "eligible")),
                        s(mean(h, "fitted")), s(mean(h, "nominal")), s(mean(h, "aligned")),
                        s(mean(g, "joint")), s(mean(h, "joint")), s(mean(h, "pre_l1"))])
    typeset("fit", ["$m$", r"$\alpha$", r"$\nu$", "Eligible", "Fit", "Nominal", "Aligned",
                    "Fixed TV", "Fit TV", r"$\ell^1$"], out)


def closed_path():
    raw, times = read("path"), read("path_cost")
    out = []
    for m in range(4, 17, 2):
        row = [str(m)]
        for a, v in [(1., .5), (.5, 2.)]:
            f = subset(raw, m=m, alpha=a, nu=v, degree=3)
            assert len(f) == (6 if m <= 10 else 0)
            row.extend([s(mean(f, x)) if f else "---" for x in ("direct", "joint")])
            for method in ("direct", "path"):
                jobs = subset(times, m=m, alpha=a, nu=v, method=method)
                assert len(jobs) == 3
                row.append(f'{np.median([r["seconds"] for r in jobs]):.3g}')
        out.append(row)
    group = (r"& \multicolumn{4}{c}{$(1,1/2)$} & \multicolumn{4}{c}{$(1/2,2)$} \\"
             r"\cmidrule(lr){2-5}\cmidrule(lr){6-9}")
    typeset("path", ["$m$"]+["Direct TV", "Path TV", "Direct (s)", "Path (s)"]*2,
            out, split=4, grouping=group)


def mesh():
    data, coarse = read("mesh"), read("info")
    out = []
    for a, v in INFO:
        for m in (6, 8, 10):
            selected = subset(data, m=m, alpha=a, nu=v)
            if not selected:
                continue
            earlier = subset(coarse, m=m, alpha=a, nu=v, degree=4)
            assert len(earlier) == len(selected) == 6
            out.append([str(m), f"{a:g}", f"{v:g}", str(int(selected[0]["grid"])),
                        s(mean(selected, "spacing")), s(mean(earlier, "aligned")),
                        s(mean(selected, "aligned")), s(mean(earlier, "joint")),
                        s(mean(selected, "mesh_joint")), s(mean(selected, "screened_joint"))])
    group = (r"\multicolumn{5}{c}{} & \multicolumn{2}{c}{Aligned mass} & "
             r"\multicolumn{3}{c}{Joint TV} \\"
             r"\cmidrule(lr){6-7}\cmidrule(lr){8-10}")
    typeset("mesh", ["$m$", r"$\alpha$", r"$\nu$", r"$\# v$", r"$\Delta v$",
                     "Four", "Grid", "Four", "Grid", "Screen"], out, grouping=group)


def excursions():
    fixed, fresh = read("excursion"), read("fresh")
    assert len(fixed) == len(fresh) == 42
    out = []
    for a, v in INFO:
        for m in (6, 8, 10):
            g = subset(fixed, m=m, alpha=a, nu=v)
            if not g:
                continue
            f = subset(fresh, m=m, alpha=a, nu=v)
            assert len(g) == len(f) == 6
            out.append([str(m), f"{a:g}", f"{v:g}", s(mean(g, "success")),
                        f'{mean(g, "attempts"):.1f}', s(mean(g, "joint")),
                        s(mean(g, "click")), upper(max(r["timeout_upper"] for r in f)),
                        interval(f, "joint"), interval(f, "click")])
    typeset("p3", ["$m$", r"$\alpha$", r"$\nu$", "$p$", "Tries", "Joint", "Click",
                   "$e_+$", "Fresh joint", "Fresh click"], out)


def interval(rows, col):
    # Round endpoints out, including the average.
    low = np.floor(mean(rows, col+"_lo")*1.e4)/1.e4
    high = np.ceil(mean(rows, col+"_hi")*1.e4)/1.e4
    return f"$[{low:.4f},{high:.4f}]$"


def timings():
    times, forecast = read("timing"), read("forecast")
    out = []
    for method, name, d in [("reject","Rejection",0),("reject","Rejection",3),
                            ("warm","C1 start",4),("fresh","Fresh paths",4)]:
        t = subset(times, method=method, degree=d)
        m = max(x["m"] for x in t)
        fit = subset(forecast, method=method, degree=d)
        assert len(fit) == 2
        vals = [x["seconds"] for x in t if x["m"] == m]
        out.append([name, str(d), f"{m:g}", seconds(np.median(vals)),
                    seconds(min(vals)), seconds(max(vals)),
                    f'{fit[0]["m"]:g}', seconds(fit[0]["seconds"]),
                    f'{fit[1]["m"]:g}', seconds(fit[1]["seconds"])])
    typeset("timing", ["Method", "$d$", "$m$", "Median", "Min", "Max",
                       "$m_1$", "Fit 1", "$m_2$", "Fit 2"], out)


if __name__ == "__main__":
    summary()
    closed_path()
    ablation()
    mesh()
    excursions()
    timings()

