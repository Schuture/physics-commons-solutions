"""Rebuild or check the numerical tables embedded in solution.md.

Keep narrative and table slots together. The --check option verifies the
rendered tables against the saved products without changing any files.
"""
import argparse
import csv
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "results"
NONSPIN = "1155 0593 1166 0259 1179 0294 1220 0295 0296 0297 0298 0195 0300 0301 0185 2480 2477".split()
SPIN = "1137 0329 2089 1141 1155 1122 1123 2102 1497 0176 0172 0178".split()
POSITIVE = SPIN[5:]


def read_csv(name):
    with (OUT / name).open() as f:
        return list(csv.DictReader(f))


def fmt(x, digits=1):
    if x is None or x == "":
        return "—"
    val = f"{float(x):.{digits}f}"
    return val[1:] if val.startswith("-") and float(val) == 0 else val


def band(x, digits=1):
    if x[0] is None:
        return "—"
    if x[1] is None:
        return f"{fmt(x[0],digits)} to beyond grid"
    if min(map(float, x)) < 0.:
        return f"[{fmt(x[0],digits)}, {fmt(x[1],digits)}]"
    return "–".join(fmt(t, digits) for t in x)


def table(headers, rows):
    def line(row):
        assert len(row) == len(headers), row
        return "| " + " | ".join(map(str, row)) + " |"
    return "\n".join([line(headers), line([":---"]+["---:"]*(len(headers)-1)), *map(line, rows)])


def reference_tables(ranges):
    tables = {}
    pts = read_csv("reference_curves.csv")
    rows = []
    for sid in ("1155", "2477", "0178"):
        for key in ("hi", "lo"):
            lev = ranges[sid][key]
            group = [r for r in pts if r["sid"] == sid and r["lev"] == lev
                     and r["N_ref"] == "2" and r["estimator"] == "point"]
            by_s = {float(r["s"]):r["A222"] for r in group}
            rows.append([f"{sid} {lev}"] + [fmt(by_s[s], 2) for s in range(8, 21, 2)])
    tables["drift"] = table(["SXS level / $s$", 8, 10, 12, 14, 16, 18, 20], rows)

    rows = []
    for sid in ("1155", "2477"):
        r = ranges[sid]
        for family in ("R2", "R45"):
            joint = r["joint"][family]
            x = [band(r["levels"][r[k]][family]["X"]["N2"]["100"], 2) for k in ("hi","lo")]
            rows.append([sid, family, band(joint["A"], 2), fmt(100*joint["fractional_half_range"]),
                         *x, band(joint["X"]["N2"]["100"], 2), band(joint["X"]["N2_mix"]["100"], 2)])
    tables["endpoints"] = table(["ID", "Ref.", "$A_\\star$", "$D$ (%)", "N2 high", "N2 next", "N2 both", "N2 mix both"], rows)

    rows = []
    for sid in POSITIVE:
        r = ranges[sid]
        inf = r["levels"][r["hi"]]
        joint = r["joint"]["R45"]
        dr = r["resolution_check"]["R45"]
        rows.append([sid, fmt(inf["legacy_A"],2), band(inf["orders"]["4"]["A"],2),
                     band(inf["orders"]["5"]["A"],2), band(joint["A"],2),
                     fmt(100*joint["fractional_half_range"],2),
                     fmt(100*dr["max_fractional_A_difference"],2),
                     " / ".join(fmt(inf["orders"][n]["phase_span_rad"],2) for n in ("4","5"))])
    tables["order"] = table(["ID", "Old high", "N4 high", "N5 high", "R45 both", "$D$ (%)",
                              "Max level diff. (%)", "Phase span 4 / 5 (rad)"], rows)

    rows = []
    for sid in POSITIVE:
        row = [sid]
        for s0, s1 in ((10, 14), (8, 16), (6, 20)):
            choose = [r for r in pts if r["sid"] == sid and int(r["resolution_rank"]) <= 2 and
                      int(r["N_ref"]) >= 4 and s0 <= float(r["s"]) <= s1]
            a = [float(p["A222"]) for p in choose]
            x = [float(p["X_N2_100"]) for p in choose]
            row.extend([fmt(100*(max(a)-min(a))/(max(a)+min(a))), band([min(x),max(x)],2)])
        rows.append(row)
    tables["window"] = table(["ID", "$D$ 10–14", "N2 10–14", "$D$ 8–16", "N2 8–16", "$D$ 6–20", "N2 6–20"], rows)

    rows = []
    for sid, f, t_list in [("1155", "R2", (0,4,6,8,12)), ("0178", "R45", (16,20,22,24))]:
        group = [r for r in read_csv("reference_projection.csv") if r["sid"] == sid and
                 r["family"] == f and float(r["t0"]) in t_list]
        for z in group:
            def interval(label, scale=1., digits=2):
                return band([scale*float(z[label+"_"+s]) for s in ("min", "max")], digits)
            rows.append([sid+" "+f, int(float(z["t0"])), fmt(z["res"],5),
                         interval("projected", digits=4), interval("total", digits=4),
                         interval("ratio"), interval("beta_A222", scale=100, digits=3)])
    tables["projection"] = table(["ID and ref.", "$t_0$", "$r$", "$p$", "$d$", "$p/r$", "$100\\beta_2$"], rows)

    rows = []
    convergence = read_csv("reference_convergence.csv")
    for sid, family in (("1155","R2"),("2477","R2"),("1497","R45"),("0176","R45"),("0172","R45"),("0178","R45")):
        group = {r["setting"]:r for r in convergence if r["sid"]==sid and r["family"]==family}
        fields = ("baseline","dt0.05","finer_both_grids","end80","end140","direct_frequencies","unsubtracted")
        rows.append([f"{sid} {family}"] + [band([group[k][f"N2_{b}"] for b in ("lo","hi")],3) for k in fields])
    tables["reference_grid"] = table(["ID and ref.", "Base", "Half step", "Finer grids", "End 80", "Cap 140",
                                      "Direct roots", "Raw"], rows)

    rows = []
    for sid, family in (("1155","R2"),("2477","R2"),("0178","R45")):
        for lev, data in ranges[sid]["levels"].items():
            d = data[family]
            rows.append([f"{sid} {lev}", family, band(d["A"], 2), band(d["X"]["N2"]["100"],2),
                         band(d["X"]["N2_mix"]["100"],2)])
    tables["resolution"] = table(["SXS level", "Ref.", "$A_\\star$", "N2", "N2 mix"], rows)

    rows = []
    for sid in SPIN:
        r = ranges[sid]
        joint = r["joint"]["R45"]
        label = sid if r["R45_within_tolerance"] else sid+"†"
        row = [label, band(joint["A"],2)]
        for model in ("N2","N2_mix"):
            row.extend(band(joint["X"][model][str(rho)], 2 if rho == 100 else 1)
                       for rho in (50,100,500))
        rows.append(row)
    tables["spin_amp"] = table(["ID", "$A_\\star$", "$X_2$ 50", "$X_2$ 100", "$X_2$ 500",
                                "$X_2^m$ 50", "$X_2^m$ 100", "$X_2^m$ 500"],rows)
    return tables


def map_tables(data, ranges):
    tables = {}
    assert set(data) == set(NONSPIN + SPIN + ["1132","0305","1355","1363","1370"])
    def x(s, metric, rho=100, model="N2", digits=1):
        return fmt(data[s]["X_table"][model][metric][str(rho)],digits)

    def k(s, rho=100, model="N2", digits=1):
        return x(s,"beta_kerr_max",rho,model,digits)

    def a(s, f, rho=100, model="N2", digits=1):
        return band(ranges[s]["joint"][f]["X"][model][str(rho)],digits)

    rows = []
    for sid in NONSPIN:
        d = data[sid]
        rows.append([sid,fmt(d["q"],2),fmt(d["chif"],3), x(sid,"beta_gof"),
                     k(sid,50), k(sid), k(sid,500), band(ranges[sid]["joint"]["R2"]["A"],2),
                     a(sid,"R2",50), a(sid,"R2"), a(sid,"R2",500), a(sid,"R45")])
    tables["mass"] = table(["ID", "$q$", "$\\chi_f$", "$G_{100}$", "$K_{50}$", "$K_{100}$",
                            "$K_{500}$", "$A_\\star$ R2", "$X_2$ 50", "$X_2$ 100", "$X_2$ 500", "R45 100"], rows)
    rows = []
    for sid in SPIN:
        d = data[sid]
        rows.append([sid, f"{d['chi_eff']:+.3f}", fmt(d["chif"],3), x(sid,"beta_gof",50), x(sid,"beta_gof"),
                     k(sid,50), k(sid), k(sid,500), *[k(sid,rho,"N2_mix") for rho in (50,100,500)]])
    tables["spin"] = table(["ID", "$\\chi_{\\rm eff}$", "$\\chi_f$", "$G_{50}$", "$G_{100}$", "$K_{50}$", "$K_{100}$",
                             "$K_{500}$", "$K^m_{50}$", "$K^m_{100}$", "$K^m_{500}$"], rows)

    split = json.loads((OUT / "audit.json").read_text())["resolution_effect_X100"]
    rows = []
    for sid in ("1155", "2477", "2102", "1497", "0176", "0172", "0178"):
        for f in (("R2","R45") if sid in ("1155","2477") else ("R45",)):
            d = split[sid][f]["N2"]
            rows.append([sid, f, *[fmt(d[k],3) for k in
                                   ("high_start_span", "max_reference_only","max_target_only","max_both")]])
    tables["split"] = table(["ID","Ref.","Span on high","Change reference","Change target","Change both"], rows)

    convergence = json.loads((OUT / "convergence_and_dw.json").read_text())
    per_level = {(r["sid"], r["lev"]): r for r in convergence["lev_convergence"]}
    rows = []
    for sid in ("1155","2477","2102","1497","0176","0172","0178"):
        hi, lo = (per_level[sid, ranges[sid][tag]] for tag in ("hi","lo"))
        for metric, key, rho in (("GoF_100","beta_gof",100), ("Kerr_100","beta_kerr_max",100),
                                 ("Kerr_500","beta_kerr_max",500)):
            assert fmt(hi[metric], 3) == x(sid,key,rho,digits=3)
        rows.append([sid, hi["lev"], lo["lev"]] +
                    [fmt(level[metric],2) for metric in ("GoF_100","Kerr_100","Kerr_500")
                     for level in (hi,lo)])
    tables["remnant_levels"] = table(["ID","High","Next","$G_{100}$ high","$G_{100}$ next",
                                      "$K_{100}$ high","$K_{100}$ next","$K_{500}$ high","$K_{500}$ next"], rows)

    rows = []
    for sid in ("1155","1355","1363","1166","1370","0305","1132"):
        d = data[sid]
        rows.append([sid,fmt(d["q"],2),fmt(d["ecc"],4),x(sid,"beta_gof"),k(sid),
                     x(sid,"beta_agn_max"),a(sid,"R2"),a(sid,"R2",100,"N2_mix"),a(sid,"R45")])
    tables["contrast"] = table(["ID", "$q$", "$e_0$", "$G$", "$K$", "$F$", "R2 N2", "R2 N2 mix", "R45 N2"], rows)

    rows = []
    for sid in ("1155", "0185", "0178"):
        for model in ("N0","N1","N2","N2_mix","N2_retro","N3","N4"):
            rows.append([sid, "`"+model+"`", *[k(sid,rho,model) for rho in (20,50,100,200,500,1000)],
                         x(sid,"beta_gof",100,model)])
    tables["ladder"] = table(["ID","Model","$K_{20}$","$K_{50}$","$K_{100}$","$K_{200}$","$K_{500}$","$K_{1000}$","$G_{100}$"], rows)

    rows = []
    for sid in ("1155","1220","0185","2477","0305","1497","0176","0172","0178"):
        rows.append([sid, k(sid), x(sid,"beta_agn_max"), x(sid,"beta_nh_max",100,"N2_mix"),
                     x(sid,"beta_A220_abs"), x(sid,"beta_A221_abs"),
                     x(sid,"beta_A220_abs",100,"N2_mix"), x(sid,"beta_A221_abs",100,"N2_mix")])
    tables["other"] = table(["ID","$K$","$F$","$H^m$","$X_0$","$X_1$","$X_0^m$","$X_1^m$"], rows)
    return tables


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--reference-only", action="store_true")
    args = parser.parse_args()
    ranges = json.loads((OUT / "reference_ranges.json").read_text())
    sections = reference_tables(ranges)
    if not args.reference_only:
        data = {r["sid"]: r for r in json.loads((OUT / "sxs_validity_map.json").read_text())}
        sections.update(map_tables(data, ranges))
    path = ROOT / "solution.md"
    orig = text = path.read_text()
    for name, tab in sections.items():
        begin, end = f"<!-- {name} -->", f"<!-- /{name} -->"
        updated = begin + "\n\n" + tab + "\n\n" + end
        text, count = re.subn(begin + r".*?" + end, lambda _: updated, text, flags=re.S)
        if count != 1:
            raise ValueError(f"Expected one slot for {name}")
    if args.check:
        if orig != text:
            raise SystemExit("Table discrepancy. Rebuild and review before posting.")
        print(f"{len(sections)} tables agree with saved data.")
    else:
        path.write_text(text)
        print(f"Updated {len(sections)} tables.")


if __name__ == "__main__":
    main()
