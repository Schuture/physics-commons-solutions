#!/usr/bin/env python3
"""Independent standard-library check of raw-to-fit arithmetic.

Reconstruct the primary predictors from raw counts, shear moduli, plane-wave
projections and individual frequency grids. Use two scalar normal equations
instead of the production least-squares routine. No simulation or imports
from the analysis code are needed.
"""
from collections import defaultdict
import csv
from math import sqrt, log, log10, fsum, isclose
from pathlib import Path
from statistics import mean

root = Path(__file__).resolve().parents[1]


def read(name):
    with (root / (name + ".tsv")).open() as f:
        yield from csv.DictReader(f, delimiter="\t")


def group(name):
    by_seed = defaultdict(list)
    for r in read("data/" + name):
        by_seed[int(r["seed"])].append(r)
    return by_seed


def same(x, y):
    if not isclose(float(x), float(y), rel_tol=3e-9, abs_tol=5e-12):
        raise ValueError(f"disagreement {x} vs {y}")


def key(r):
    return r["model"], float(r["Tp"])


def check_beta(values,lo,hi,estimate):
    """Test the likelihood score using the closed-form power integral.

    d log Z / d beta = E[log omega]. Its derivative is the strictly
    positive variance of log omega, so a zero score identifies the maximum.
    """
    if len(values)<10:
        assert estimate=="NA"
        return
    assert lo>0 and all(lo<=x<=hi for x in values)
    k=1+float(estimate)
    if abs(k)<1e-7:
        expectation=(log(lo)+log(hi))/2 + k*log(hi/lo)**2/12
    else:
        expectation=(hi**k*log(hi)-lo**k*log(lo))/(hi**k-lo**k)-1/k
    assert abs(mean(map(log,values))-expectation)<1e-8


def check_ka_lists(modes, cfg, cut):
    """Independently audit each tail frequency and the alternate grid."""
    fine=group_control()
    scales={key(r):float(r["w0"]) for r in read("audit/posted_summary")}
    controls={float(r["Tp"]):r for r in read("tables/grid_check")}
    edges={float(r["Tp"]):r for r in read("audit/posted_edges")}
    for choice,filename in [("historical","audit/posted_edge_tail"),("new","tables/KALJ_tail")]:
        actual={(int(r["seed"]),int(r["start"])):float(r["omega"]) for r in read(filename)}
        expected={}
        for pair,record in cut.items():
            if pair[0]!="KALJ":
                continue
            tp=pair[1]
            ids=[i for i,r in cfg.items() if key(r)==pair and r["N"]=="1024" and r["EH2_ok"]=="1"]
            if choice=="historical":
                lo,hi=.15*scales[pair],.50*scales[pair]
            else:
                lo,hi=float(record["lo"]),float(record["hi"])
            def select(data):
                return {(i,int(t["start"])):float(t["omega"]) for i in ids for t in data[i]
                        if float(t["N_eff"])>=3 and lo<=float(t["omega"])<=hi}
            vals=select(modes)
            expected.update({z:v for z,v in vals.items() if v>2})
            if choice=="historical":
                r=edges[tp]
                low=[v for v in vals.values() if v<=2]
                same(len(vals),r["new_full"])
                same(len(low),r["new_at_2"])
                check_beta(list(vals.values()),lo,hi,r["beta_full"])
                check_beta(low,lo,hi,r["beta_at_2"])
            else:
                v=list(select(fine).values())
                same(len(v),controls[tp]["band17"])
                check_beta(v,lo,hi,controls[tp]["beta17"])
        assert expected.keys()==actual.keys()
        for k,v in expected.items():
            same(v,actual[k])
        print(len(expected), "individual frequencies checked at",choice,"edges")


def group_control():
    by_seed=defaultdict(list)
    for r in read("controls/grid17/modes"):
        by_seed[int(r["seed"])].append(r)
    return by_seed


def from_raw():
    cfg = {int(r["seed"]): r for r in read("data/configs")}
    rates, waves, modes = map(group, ("gamma", "pw", "modes"))
    states = list(read("states"))
    summary = {key(r): r for r in read("summary_PC011568")}
    cut = {key(r): r for r in read("tables/cutoff")}
    tails = set()
    full, clipped = [], []
    for s in states:
        pair = key(s)
        row = summary[pair]
        cmp = cut[pair]

        def ids(size):
            first = int(s["seed"+size])
            return [i for i in range(first, first+int(s["n"+size]))
                    if cfg[i]["min_ok"] == cfg[i]["EH2_ok"] == "1"]
        small, large = ids("1"), ids("4")
        same(len(small), row["n1k"])
        same(len(large), row["n4"])
        w0 = mean(sqrt(float(cfg[k]["G_xy"])) for k in large)
        same(w0, row["w0"])
        yp, pp = [], []
        for i in large:
            ws = [r for r in rates[i] if float(s["wlo"]) <= round(float(r["omega"]),8) <= float(s["whi"])]
            yp.append(mean((float(r["eta04_xy"])+float(r["eta04_pu"]))/(2*float(r["omega"])**3)
                           for r in ws))
            c = cfg[i]
            rho, g, bulk = map(float,(c["rho"],c["G_xy"],c["K"]))
            points = [r for r in waves[i] if 1 <= int(r["nx"])**2 + int(r["ny"])**2 <= 16]
            same(len(points), 24)
            pp.append(rho**2/(4*g)*mean(float(r["sT_"+d])/g**2+float(r["sL_"+d])/(bulk+g)**2
                                         for r in points for d in ("xy","pu")))
            same(pp[-1], c["B3_pw_avg"])
        y, p = mean(yp)*w0*w0, mean(pp)*w0*w0
        same(y, row["B3_dl"])
        same(p, row["B3_pw_dl"])
        for clip, dest in ((False, full),(True, clipped)):
            cum = band = 0
            freqs = []
            for i in small:
                assert float(cfg[i]["omega_max"]) >= .5*w0
                same(len(modes[i]), cfg[i]["n_phm"])
                for z in modes[i]:
                    w = float(z["omega"])
                    if float(z["N_eff"]) < 3 or w/w0 > .5:
                        continue
                    if pair[0]=="KALJ" and w > 2:
                        if clip:
                            continue
                        if w/w0 >= .15:
                            tails.add((i,int(z["start"])))
                    cum += 1
                    if w/w0 >= .15:
                        band += 1
                        freqs.append(w)
            suffix = "_clipped" if clip else ""
            check_beta(freqs,.15*w0,.50*w0,cmp["beta"+suffix])
            if clip and pair[0]=="KALJ":
                check_beta(freqs,.15*w0,2.,cmp["beta_correct_support"])
            if not clip:
                check_beta(freqs,.15*w0,.50*w0,row["beta_mle"])
            same(cum, cmp["cum"+suffix])
            same(band, cmp["band"+suffix])
            n = cum / (1024*len(small))
            A = band / (1024*len(small)*(.5**5-.15**5)/5)
            if not clip:
                for x,f in ((cum,"n_cum"),(band,"n_modes"),(n,"n_qlm"),(A,"Ag4_dl")):
                    same(x, row[f])
            dest.append((pair[0],y,p,n,A))
    assert len(states) == len(summary) == 16
    assert tails == {(int(r["seed"]),int(r["start"])) for r in read("tables/KALJ_tail")}
    print(len(cfg), "configurations,", len(tails), "KA frequencies in the new bands above 2")
    check_ka_lists(modes,cfg,cut)
    return full, clipped


def fit_check(rows, sample):
    prefix = "audit/posted_" if sample=="posted" else "tables/"
    main = {(r["predictor"],r["objective"]):r for r in read(prefix+"fits") if r["sample"]==sample}
    folds = {(r["predictor"],r["objective"],r["held"]):r for r in read(prefix+"folds") if r["sample"]==sample}
    slopes = {(r["predictor"],r["target"]):r for r in read(prefix+"slopes")
              if r["sample"]==sample and r["subset"]=="all"}
    for col,name in [(3,"n"),(4,"A4")]:
        for target in ("total","excess"):
            data = [(log10(r[col]),log10(r[1]-(r[2] if target=="excess" else 0)))
                    for r in rows if r[col]>0 and (target=="total" or r[1]>r[2])]
            x,y = zip(*data)
            slope = fsum((a-mean(x))*(b-mean(y)) for a,b in data)/fsum((a-mean(x))**2 for a in x)
            same(slope,slopes[name,target]["slope"])
            same(len(data),slopes[name,target]["n"])
        for loss in ("relative","absolute"):
            all_errors = []
            for held in [None]+sorted({r[0] for r in rows}):
                dat = [r for r in rows if r[0]!=held]
                scale = [1/r[1]**2 if loss=="relative" else 1. for r in dat]

                def dot(i,j):
                    return fsum(w*r[i]*r[j] for r,w in zip(dat,scale))
                det = dot(2,2)*dot(col,col)-dot(2,col)**2
                a = (dot(2,1)*dot(col,col)-dot(col,1)*dot(2,col))/det
                b = (dot(col,1)*dot(2,2)-dot(2,1)*dot(2,col))/det
                ref = main[name,loss] if held is None else folds[name,loss,held]
                same(a, ref["a"])
                same(b, ref["b"])
                pred = [(a*r[2]+b*r[col])/r[1] for r in rows if not held or r[0]==held]
                err = [abs(log10(p)) if p>0 else float("nan") for p in pred]
                if held:
                    all_errors.extend(err)
                    if min(pred)>0:
                        same(mean(err), ref["mae_dex"])
                    else:
                        assert ref["mae_dex"]=="NA"
                else:
                    if min(pred)>0:
                        same(sqrt(mean(t*t for t in err)),ref["rms_dex"])
                        avg = mean(log10(r[1]) for r in rows)
                        same(1-fsum(t*t for t in err)/fsum((log10(r[1])-avg)**2 for r in rows),ref["R2_log"])
                    else:
                        assert ref["rms_dex"]==ref["R2_log"]=="NA"
            assert len(all_errors)==16
            e = mean(all_errors)
            if e==e:
                same(e,main[name,loss]["lomo_dex"])
            else:
                assert main[name,loss]["lomo_dex"]=="NA"
            print(sample, name, loss, main[name,loss]["a"], main[name,loss]["b"], "LOMO", format(e,".7g"))


if __name__ == "__main__":
    posted = [(r["model"], *[float(r[t]) for t in ("B3_dl","B3_pw_dl","n_qlm","Ag4_dl")])
              for r in read("audit/posted_summary")]
    fit_check(posted, "posted")
    a,b = from_raw()
    fit_check(a, "full")
    fit_check(b, "clip2")
    print("Independent counts, damping, slopes, fits and held-out scores agree.")
