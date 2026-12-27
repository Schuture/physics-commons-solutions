#!/usr/bin/env python3
"""Independent checks of the regenerated and revised numerical claims.

No generator, analysis or table-builder imports. Reconstruct the paired
shifts from the saved sums, compute the budgets from semi-analytic data,
verify charge scaling and mass-independence checks, and repeat the S4
jackknife and all ratio bootstraps with separate formulas.
"""
import json
import math
from pathlib import Path
import shlex
from statistics import mean, stdev

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
S4, V99 = "S4_hf_tag", "V_0.99"
S2, S3 = "S2_lep_med", "S3_tight_bare"
V_MAP = {"S0_incl": "0.99", "S1_had_loose": "0.99", S2: "0.36",
         S3: "0.19", "S3_tight_dress05": "0.19", S4: "0.36", "S4b_hf_isoveto": "0.36"}
FS = ("mu", "b", "c")
Q = {"mu": 0., "b": 1/3, "c": 2/3}  # magnitude for the mixed floor only


def read(file):
    return json.loads((DATA/file).read_text())


def verify_multiplicities():
    """Bound the distinction between direct sampling and the finite retry."""
    def intensity(m, q):
        return 2*q*q/(137.035999084*math.pi)*(2*math.log(91.1876/m)-1)*math.log(1.e4)
    for f, mass, charge in [("mu",.1056583755,-1), ("b",4.78,-1/3), ("c",1.50,2/3)]:
        rate = intensity(.51099895e-3,-1) + intensity(mass,charge)
        p = math.fsum(math.exp(-rate)*rate**k/math.factorial(k) for k in range(2,13))
        tail = 1 - math.exp(-rate)*(1+rate) - p
        fail = (1-p)**200
        print(f"{f:>2}  P(2..12)={p:.8f}  P(>12)={tail:.3g}  P(200 failures)={fail:.5g}")
        assert 0 < tail < 9.7e-9 and fail < 4.8e-28


def close(x, y, label="numerical mismatch", rel=3e-10, absolute=1e-14):
    if not math.isclose(x, y, rel_tol=rel, abs_tol=absolute):
        raise ValueError(f"{label}  {x} != {y}")


def fixed(s, f, semi):
    key = "AFB_" + f
    v = V_MAP[s]
    ir = semi["isr_table"][v]
    isch = [ir[t][key] for t in ("KF_FOT2_3", "QEDE_FOT2_4", "Prag_FOT2_5")]
    isr = math.hypot(ir["YFS_EEX3"][key]-ir["YFS_EEX2"][key], .5*(max(isch)-min(isch)))
    configs = semi["pair_table"][v]["configs"]
    pi = {k: val[key] for k,val in configs.items()}
    base = semi["pair_table"][v]["base_no_pairs"][key]
    p4 = pi["ISPP4_kniehl"]
    vp = [pi["ISPP4_"+w] for w in ("kniehl","disp_low","disp_high","disp_full")]
    pairs = math.hypot(min(abs(p4-pi["ISPP3_kniehl"]), .35*abs(p4-base)),
                       .5*(max(vp)-min(vp)), pi["ISPP4_plus_ISS"]-p4)
    h = .02 if f=="mu" or s in (S2,S3,"S3_tight_dress05") else (.015 if s=="S0_incl" else .025)
    g = Q[f]*.118*2.4952/(137.035999084*math.pi**2*91.1876)
    return isr, pairs, h, g


def summarize(rows, s):
    raw = [b["sums"][s] for b in rows]
    d = [b[0][1]/b[0][0] - b[1][1]/b[1][0] for b in raw]
    a = [math.fsum(r[k][1] for r in raw)/math.fsum(r[k][0] for r in raw) for k in range(3)]
    return mean(d), stdev(d)/math.sqrt(len(d)), a[0]-a[2], a


def total(y, inputs, guard=1.):
    m, e, f, _ = y
    i, p, h, g = inputs
    return math.hypot(i, p, h*f, g, .15*(abs(m)+guard*e))


def batch8_sum(archive, sel):
    d = []
    raw = [r["results"] for r in archive]
    for r in raw:
        d.append(r["CEEX2"][sel][2]-r["CEEX2_noIFI"][sel][2])
    def pooled(k):
        return math.fsum(r[k][sel][0]*r[k][sel][2] for r in raw) / math.fsum(r[k][sel][0] for r in raw)
    return mean(d), stdev(d)/math.sqrt(len(d)), pooled("CEEX2")-pooled("CEEX2_noFSR"), None


def verify_scan(summary, final):
    scan = read("mc_conv.json")
    production = read("mc_main_batches.json")
    moments = read("ifi/replay.json")["runs"]
    assert len(moments)==15
    assert [r["index"] for r in summary["conv_mu"]] == [0,2,4,6,8,9,10]
    assert [r["index"] for r in final["eps_convergence"]["mu"]["1.0e-04"]] == [2,9]
    for record in moments:
        source = record["source"]
        index = record["index"]
        old = (scan if source=="mc_conv" else production)[index]
        assert old["flavor"]=="mu" and old["eps"]==record["eps"]
        printrow = next(t for t in summary["replay"][source] if t["index"]==index)
        for k, s in enumerate((S4,V99)):
            values = [old["results"][sch][s] for sch in ("CEEX2","CEEX2_noIFI")]
            sig = np.array([row[0] for row in values])
            afb = np.array([row[2] for row in values])
            var = 0.
            for n, strata in zip(record["N"],record["moments"],strict=True):
                mean_sum = np.zeros(2)
                raw_second = np.zeros((2, 2))
                for sign, (a,b,aa,bb,ab) in zip((-1,1),strata[k],strict=True):
                    co = (sign-afb)/sig
                    mean_sum += co * [a,b]
                    raw_second += np.outer(co, co)*np.array([[aa,ab],[ab,bb]])
                cov = (n*raw_second - np.outer(mean_sum,mean_sum))/(n-1)
                var += cov[0,0] + cov[1,1] - 2*cov[0,1]
            close(math.sqrt(var), printrow[s]["se"], "paired event SE")
            close(afb[0]-afb[1], printrow[s]["shift"], "on-off difference", absolute=3.e-13)
    print("Recovered both repeated cutoff entries and checked all 15 paired replays.")


def bootstrap_comparison(name, audit, raw, semi, final, result):
    match = audit["comparisons"][name]
    sm, sq = match["mu_selection"], match["quark_selection"]
    cuts = {"mu": sm, "b": sq, "c": sq}
    inputs = {f: fixed(cuts[f], f, semi) for f in FS}
    bs = audit["bootstrap"]
    rng = np.random.default_rng(bs["seed"])
    vals = {}
    for f in FS:
        x = np.array([b["sums"][cuts[f]] for b in raw[f]])
        n = len(x)
        weights = rng.multinomial(n, np.ones(n)/n, bs["draws"])
        d = x[:,0,1]/x[:,0,0] - x[:,1,1]/x[:,1,0]
        i,p,h,g = inputs[f]
        results = []
        for w in np.array_split(weights, 50):
            m = np.sum(w*d, axis=1)/n
            sd = np.sqrt(np.sum(w * (d[None,:]-m[:,None])**2,axis=1) / (n*(n-1)))
            a = []
            for k in (0,2):
                a.append(np.sum(w*x[:,k,1],axis=1) / np.sum(w*x[:,k,0],axis=1))
            t2 = i*i+p*p+g*g+(h*(a[0]-a[1]))**2
            results.append(np.column_stack([np.sqrt(t2+.15**2*(abs(m)+sd)**2),
                                             np.sqrt(t2+.15**2*m*m)]))
        vals[f] = np.concatenate(results)
        row = final["budgets_by_selection_current"][cuts[f]]["AFB_"+f]
        close(vals[f][:,0].std(ddof=1), row["total_mc_se"], "budget SE")
    for f in ("b","c"):
        ratios = vals[f] / vals["mu"]
        key = f"AFB{f}_over_AFBmu_abs_mc_se"
        close(ratios[:,0].std(ddof=1), final["reduction_ratios"][name][key])
        close(ratios[:,0].std(ddof=1), result["asymmetry_ratio_numerical_se_by_selection"][name][f])
        for col, rule in enumerate(("guarded","without_guard")):
            u = match[f][rule]
            den = total(summarize(raw["mu"],sm),inputs["mu"],1-col)
            num = total(summarize(raw[f],sq),inputs[f],1-col)
            close(num/den, u["ratio"], "nominal ratio")
            close((num/vals["mu"][:,col]).std(ddof=1), u["mu_only_se"], "muon portion of SE")
            close((vals[f][:,col]/den).std(ddof=1), u["quark_only_se"], "quark portion of SE")
            close(ratios[:,col].std(ddof=1), u["mc_se"], "bootstrap SE")
            np.testing.assert_allclose(np.percentile(ratios[:,col],[2.5,97.5]),
                                       u["bootstrap_p025_p975"], rtol=1.e-10)
    close(np.corrcoef((vals["b"]/vals["mu"])[:,0], (vals["c"]/vals["mu"])[:,0])[0,1],
          match["bc_corr_guarded"], "correlation")


def support_checks(final, result):
    """Reconstruct the non-asymmetry summary and result.json budgets."""
    old = read("mc_main.json")
    rows = final["budgets_by_selection_current"]
    for sel in (S4, S2):
        w = {r["flavor"]:r["results"]["CEEX2"][sel][0] for r in old}
        had = sum(w[f] for f in ("u","d","s","c","b"))
        close(had/w["mu"], rows[sel]["R_mu"]["central"])
        for f in ("b","c"):
            close(w[f]/had, rows[sel]["R_"+f]["central"])
    for key, entry in result["modeling_budgets"].items():
        row = rows[{"S2":S2, "S4":S4}[entry["selection"]]][key.removesuffix("_matched_S4")]
        close(row["total_modeling"], entry["u"])
        if "numerical_se" in entry:
            close(row["total_mc_se"], entry["numerical_se"])


def check_commands():
    """Require every supplied net to have a matching regeneration command."""
    shell = (ROOT/"code/run_ifi.sh").read_text().splitlines()
    staged = {}
    for line in shell:
        if not line.startswith(".build/ifi net "):
            continue
        parts = shlex.split(line)
        _, _, filename, flavor, eps, n, first = parts[:7]
        counts = list(map(int, parts[7:10]))
        mass_ov = float(parts[10]) if len(parts) > 10 else None
        name = Path(filename).name
        assert name not in staged
        staged[name] = (flavor, float(eps), int(n), int(first), counts, mass_ov)
    expected = {p.name for p in (DATA/"ifi").glob("*.json") if p.name!="replay.json"}
    assert set(staged)==expected, "saved runs differ from run_ifi.sh"
    for name, (flavor,eps,n,first,counts,mass_ov) in staged.items():
        x = read("ifi/"+name)
        assert (x["flavor"],x["eps"],x["counts"])==(flavor,eps,counts), name
        if mass_ov is not None:
            close(x["m_f"], mass_ov, f"mass override in {name}", rel=1e-9)
        assert [b["seed"] for b in x["batches"]]==list(range(first,first+n)), name
    print("Checked all production and diagnostic seeds, masses and sizes against run_ifi.sh.")


def main():
    audit, final, semi = [read(fn+".json") for fn in ("ifi_summary","final_budget","semi_analytic_results")]
    result = json.loads((ROOT/"result.json").read_text())
    assert result["verdict"]=="partial"
    check_commands()
    verify_multiplicities()
    verify_scan(audit, final)
    b8 = read("mc_main_batches.json")
    raw, seen = {}, set()
    totals, b8_totals = {}, {}
    for f in FS:
        run = read("ifi/"+f+".json")
        assert run["flavor"]==f and run["eps"]==1.e-4 and run["mode"]=="net"
        assert run["schemes"]==["CEEX2","CEEX2_noIFI","CEEX2_noFSR"]
        raw[f] = run["batches"]
        seeds = [r["seed"] for r in raw[f]]
        assert not set(seeds).intersection(seen)
        assert seeds==list(range(seeds[0], seeds[0]+len(seeds)))
        seen.update(seeds)
        meta = audit["nominal"][f]["metadata"]
        assert meta["n_points"]==len(raw[f])*sum(run["counts"]) and seeds==meta["batch_seeds"]
        for s in [*V_MAP, V99]:
            y = summarize(raw[f],s)
            info = audit["nominal"][f]["selections"][s]
            close(y[0], info["CEEX2_minus_noIFI"]["mean"])
            close(y[1], info["CEEX2_minus_noIFI"]["se"])
            close(y[2], info["fsr_shift_signed"])
            close(y[3][0]-y[3][1], info["ifi_shift_pooled"])
            if s==V99:
                continue
            row = final["budgets_by_selection_current"][s]["AFB_"+f]
            args = fixed(s,f,semi)
            i,p,h,g = args
            for a,b in [(y[0],row["ifi_shift_signed"]), (y[1],row["ifi_diff_se"]),
                        (y[3][0],row["central"]), (i,row["u_isr"]), (p,row["u_pairs"]),
                        (h*abs(y[2]),row["u_fsr"]), (math.hypot(g,.15*(abs(y[0])+y[1])),row["u_ifi"])]:
                close(a,b)
            tot = totals[s,f] = total(y,args)
            close(tot,row["total_modeling"])
            prev = batch8_sum([r for r in b8 if r["flavor"]==f],s)
            b8_totals[s,f] = total(prev,args)
            close(b8_totals[s,f],info["batch8_fixed_u"])
        print(f"{f:>2}  {meta['n_points']:>10,d} points  S4 IFI = {summarize(raw[f],S4)[0]:+.7e} "
              f"+/- {summarize(raw[f],S4)[1]:.3e}")

    assert {f.stem for f in (DATA/"ifi").glob("check_*.json")} == set(audit["other_runs"])
    for key, entry in sorted(audit["other_runs"].items()):
        scan = read(f"ifi/{key}.json")
        seeds = [b["seed"] for b in scan["batches"]]
        assert not seen.intersection(seeds), f"duplicate seeds in {key}"
        seen.update(seeds)
        assert len(seeds)*sum(scan["counts"]) == entry["metadata"]["n_points"]
        for sel in ("S0_incl", S2, S3, S4, V99):
            p = entry["selections"][sel]["CEEX2_minus_noIFI"]
            m, e, *_ = summarize(scan["batches"], sel)
            close(m, p["mean"])
            close(e, p["se"])

    # Independent verification of mass-independence table
    for f, chk in (("b", "check_b_m_mu"), ("c", "check_c_m_mu")):
        light = read(f"ifi/{chk}.json")["batches"]
        for sel in ("S0_incl", S2, S3, S4, V99):
            m_nom, e_nom, *_ = summarize(raw[f], sel)
            m_lt, e_lt, *_ = summarize(light, sel)
            rec = audit["mass_independence"][f]["selections"][sel]
            close(m_lt - m_nom, rec["diff_light_minus_nom"])
            close(math.hypot(e_nom, e_lt), rec["se_diff"])
            assert abs(rec["z_score"]) < 3.0, f"unexpected mass shift for {f} {sel}: z={rec['z_score']}"
        print(f"Mass independence verified for {f} (max |z| = "
              f"{max(abs(audit['mass_independence'][f]['selections'][s]['z_score']) for s in ('S0_incl',S2,S3,S4,V99)):.2f}).")

    for name, comp in audit["comparisons"].items():
        a, b = comp["quark_selection"], comp["mu_selection"]
        for f in ("b","c"):
            ratio = totals[a,f] / totals[b,"mu"]
            close(b8_totals[a,f]/b8_totals[b,"mu"],comp[f]["batch8_fixed"])
            close(ratio,comp[f]["guarded"]["ratio"])
            close(ratio,final["reduction_ratios"][name][f"AFB{f}_over_AFBmu_abs"])
            close(ratio,result["asymmetry_ratios_by_selection"][name][f])

    args = {f: fixed(S4,f,semi) for f in FS}
    for f in ("b","c"):
        q, mu = totals[S4,f], totals[S4,"mu"]
        var = 0.
        for species in (f,"mu"):
            b = raw[species]
            vals = []
            for j in range(len(b)):
                u = total(summarize(b[:j]+b[j+1:],S4),args[species])
                vals.append(u/mu if species==f else q/u)
            var += stdev(vals)**2*(len(b)-1)**2/len(b)
        check = audit["comparisons"][S4][f]["guarded"]
        close(math.sqrt(var), check["jackknife_se"])
        print(f"{f}/mu  S4 = {q/mu:.6f} +/- {check['mc_se']:.6f}  jackknife {math.sqrt(var):.6f}")
    for name in audit["comparisons"]:
        bootstrap_comparison(name, audit, raw, semi, final, result)
    for group in ("current","improved","sensitivity_ho05"):
        for sel, rows in final["budgets_by_selection_"+group].items():
            for r in rows.values():
                close(math.hypot(*r["u_pairs_breakdown"].values()), r["u_pairs"])
                close(math.hypot(*(r["u_"+k] for k in ("isr","fsr","ifi","pairs","qmass_eff","tau_decay_qed"))),
                      r["total_modeling"])
    for key in ("P_tau","AFB_pol_tau"):
        r = final["summary_current_realistic"][key]
        ts = read("tau_qed_results.json")["decay_qed_summary"]
        decay = math.hypot(ts["dP_SD_pi"],ts["dP_rho_merge50"])*(1. if key=="P_tau" else .75)
        assert (decay/r["total_modeling"])**2 > .999
    support_checks(final, result)
    print("Verified all quoted comparisons, mass-independence tests, ratio bootstraps and budget sums.")


if __name__=="__main__":
    main()
