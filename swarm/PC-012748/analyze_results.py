#!/usr/bin/env python3
"""Compute all ratios from saved densities and recreate the revised tables.

Run without arguments for a read-only report. --write regenerates the CSVs.
All samples use a steady denominator at matched accumulated dose.
"""
import argparse
import math
from pathlib import Path
from resolve import (CORE, OTHER_T, FREQ, CHECKS, GRIDS, ABLATIONS, BINDING_SCAN,
                     BINDINGS, STATES, DATA, WIDTH, KAVG)
from measure import (read, write, endpoint, measure, bins, paired, rates, ratio,
                     threshold_pair)

def fmt(x):
    return "—" if x is None else f"{x:.7g}"

def reports(title, rows, keys):
    print("\n" + title)
    print(" ".join(keys))
    for r in rows:
        print(" ".join(str(r[k]) if isinstance(r[k],str) else fmt(r[k]) for k in keys))

def diagnostics():
    raw = read(DATA/"controller_checks.csv")
    lookup = {r["tag"]:r for r in raw}
    for r in raw:
        if r["pulsed"] == "0":
            continue
        kind, duration, setting, phase = r["tag"].split("_")
        base = "cycles" if setting == "macro" else setting
        c = lookup[f"{kind}_{duration}_{base}_c"]
        assert float(r["dpa"])==float(c["dpa"])
        assert setting=="macro" or (int(r["n_macro"])==0 and int(r["force_exact"])==1)
        def pc(k):
            return ratio(float(r[k]),float(c[k]))
        def pct(x):
            return 100*float(x["R_IV"])/(float(x["R_IV"])+float(x["S_V"]))
        delay = 1-WIDTH if phase=="p" else int(phase[:-2])*1e-3
        yield dict(tag=r["tag"], reference=c["tag"], delay_s=delay, rtol=float(r["rtol"]),
                   atol=float(r["atol"]), state="REJECT_MACRO" if setting=="macro" else "REPLAY",
                   N_Vcl_p=float(r["N_Vcl"]), N_Vcl_c=float(c["N_Vcl"]),
                   Vcl_pc=pc("N_Vcl"), HV_pc=pc("N_HV"), sw_pc=pc("swelling"),
                   recomb_pct_p=pct(r), recomb_pct_c=pct(c))

def load(case):
    x = read(STATES/(case.name+".csv"))
    assert x and list(x[0])[-len(case.columns):]==case.columns
    for r in x:
        assert float(r["rtol"])==case.rtol and float(r["atol"])==case.atol
        assert float(r["f"])==case.f and r["kind"]==case.kind and int(r["T0"])==case.T
        i = int(r["cycle"])
        assert int(r["n_macro"])==0 and int(r["n_exact"])==int(r["pulsed"])*i
        assert math.isclose(float(r["dpa"]),i/case.f*KAVG,rel_tol=1.e-13)
        actual_t = float(r["t_end"])
        target_t = (i-1)/case.f+WIDTH+float(r["delay_s"]) if int(r["pulsed"]) else i/case.f
        assert math.isclose(actual_t,target_t,rel_tol=1.e-13,abs_tol=1.e-15)
        assert all(math.isfinite(float(r[k])) for k in case.columns)
    return x

def condense(r, case, tag):
    d = measure(r,tag)
    d.update(N_I=case.grid[0], N_V=case.grid[1], N_He=case.grid[2], N_VH=case.grid[3])
    for k in ("cons_I","cons_V","cons_He","source_V_err","source_He_err"):
        if d[k] > 1.e-6:
            raise ValueError((case.name,tag,k,d[k]))
    return d

def processed(cases):
    tables = {}
    main, comparisons, phases, phase_ratios = [],[],[],[]
    spacing = []
    sensitivity, controls, counts, history = [],[],[],[]
    thresholds, threshold_sens, threshold_vars, threshold_abls, threshold_hist = [], [], [], [], []
    binding_scan = []
    r573 = rates(573)
    for case in cases:
        raw = load(case)
        key = case.kind
        if case in CORE + OTHER_T:
            end_by_cyc = {}
            for r in raw:
                if r["delay_s"] in ("", str(1./case.f-WIDTH)):
                    mode = "p" if int(r["pulsed"]) else "c"
                    history.append(condense(r,case,f"{case.name}_{r['cycle']}_{mode}"))
                    end_by_cyc.setdefault(int(r["cycle"]), {})[mode] = r
            if case in CORE:
                for cyc in sorted(end_by_cyc):
                    if {"c", "p"} <= set(end_by_cyc[cyc]):
                        for m_min in range(1, 9):
                            row = threshold_pair(end_by_cyc[cyc]["c"], end_by_cyc[cyc]["p"], m_min)
                            row["cycle"] = cyc
                            threshold_hist.append(row)
        if case.duration==200:
            times = [200]
        else:
            times = [200,1000]
        for t in times:
            i = round(t*case.f)
            pair = []
            raw_pair = []
            label = {"noHe":"no_He_control", "dft":"baseline", "xol":"weak_binding"}[key]
            for p in (0,1):
                r = endpoint(raw,i,p)
                raw_pair.append(r)
                if case.f==1:
                    tag = f"s1_{key}_T{case.T}_f1_" + ("1000_" if t==1000 else "")
                else:
                    tag = f"s2_{key}_T{case.T}_f{case.f:g}_"
                tag = case.prefix + tag + ("puls" if p else "cont")
                d = condense(r,case,tag)
                pair.append(d)
                if case in CORE+OTHER_T+FREQ:
                    main.append(d)
                if case in CORE+CHECKS+GRIDS and case.T==573 and t==200 and case.f==1:
                    side = "p" if p else "c"
                    control = dict(d)
                    control["tag"] = f"abl_{case.prefix}{label}_{side}573"
                    controls.append(control)
                if case in CORE + OTHER_T and case.kind!="noHe":
                    nh, strict, tail = d["N_HV"], d["N_HV_strict"], d["N_HV_tail"]
                    counts.append(dict(tag=tag,N_HV=nh,N_He1V1=d["N_He1V1"],
                                  N_He1V2=d["N_He1V2"],fraction_11=d["N_He1V1"]/nh,
                                  strict_explicit=strict,strict_upper=strict+tail,
                                  all_in_1e_14=nh*1.e-14,strict_in_1e_14=strict*1.e-14,
                                  all_in_1e_8=nh*1.e-8,strict_in_1e_8=strict*1.e-8))
                if case.kind=="dft" and case.f==1 and t==case.duration and case in CORE+OTHER_T:
                    mode = "pulsed" if p else "cont"
                    tables[f"dist_T{case.T}_1Hz_{mode}.csv"] = [
                        b for b in bins(r) if b["conc_m3"] >= case.atol]
            c,p = pair
            rc_raw, rp_raw = raw_pair
            comparison = paired(c,p)
            if case in CORE+OTHER_T+FREQ:
                comparisons.append(comparison)
            if case in CORE:
                for m_min in range(1, 13):
                    row = threshold_pair(rc_raw, rp_raw, m_min)
                    row["time_s"] = t
                    thresholds.append(row)
                if t == 200:
                    for k_min in range(2, 9):
                        row = threshold_pair(rc_raw, rp_raw, k_min, by_constituents=True)
                        row["variant"] = "constituents_p_plus_m"
                        threshold_vars.append(row)
            if case in CORE+CHECKS+GRIDS and case.T==573 and case.f==1:
                if t == 200:
                    sensitivity.append(dict(case=case.name, rtol=case.rtol, atol=case.atol,
                                        grid="x".join(str(n) for n in case.grid),
                                        Vcl_pc=comparison["Vcl_pc"], HV_pc=comparison["HV_pc"],
                                        sw_pc=comparison["sw_pc"], N_Vcl_p=p["N_Vcl"],
                                        N_HV_p=p["N_HV"], sw_p=p["swelling"], sw_c=c["swelling"]))
                for m_min in range(1, 13):
                    tp = threshold_pair(rc_raw, rp_raw, m_min)
                    threshold_sens.append(dict(
                        case=case.name, kind=case.kind, time_s=t, rtol=case.rtol, atol=case.atol,
                        grid="x".join(str(n) for n in case.grid), m_min=m_min,
                        M_tot_p=tp["M_tot_p"], M_tot_c=tp["M_tot_c"],
                        R_S=tp["R_S"], R_S_notail=tp["R_S_notail"], resolved=tp["resolved"]))
            if case in ABLATIONS:
                ablation_name = case.prefix.rstrip("_")
                for m_min in range(1, 13):
                    tp = threshold_pair(rc_raw, rp_raw, m_min)
                    ok = bool(tp["resolved"])
                    threshold_abls.append(dict(
                        ablation=ablation_name, options=case.options, kind=case.kind,
                        m_min=m_min, M_bare_p=tp["M_bare_p"], M_HV_p=tp["M_HV_p"],
                        M_tot_p=tp["M_tot_p"], M_bare_c=tp["M_bare_c"], M_HV_c=tp["M_HV_c"],
                        M_tot_c=tp["M_tot_c"], R_S=tp["R_S"] if ok else None,
                        resolved=tp["resolved"]))
            if case in BINDING_SCAN or (case in CORE and case.kind in ("dft", "xol") and t == 200):
                if case in BINDING_SCAN:
                    eb_val = float(case.options.split("=")[1])
                else:
                    eb_val = 2.30 if case.kind == "dft" else r573["Eb_weak"]
                tau_d = r573["Omega_a"] / (r573["k_HeV"] * math.exp(-eb_val / (8.617333262e-5 * 573.)))
                rs_map = {m: threshold_pair(rc_raw, rp_raw, m)["R_S"] for m in (1, 2, 3, 4)}
                binding_scan.append(dict(
                    case=case.name, Eb_eV=eb_val, tau_d_s=tau_d,
                    R_m1=rs_map[1], R_m2=rs_map[2], R_m3=rs_map[3], R_m4=rs_map[4],
                    N_HV_p=p["N_HV"], N_HV_c=c["N_HV"], R_HV=comparison["HV_pc"]))
            if case in FREQ or (case in CHECKS and case.kind=="dft" and t==200):
                # Use the same tolerances for all pulse rates including 1 Hz.
                spacing.append(dict(case=case.name,f=case.f,shots=i,shot_dpa=KAVG/case.f,
                    K_inst=p["K_inst"],gap_s=p["t_off"],rtol=case.rtol,atol=case.atol,
                    HV_pc=comparison["HV_pc"],f_HV_pc=case.f*comparison["HV_pc"],
                    Icl_pc=comparison["Icl_pc"],sw_pc=comparison["sw_pc"],
                    N_HV_p=p["N_HV"],N_HV_c=c["N_HV"],mean_V_HV_p=p["mean_V_HV"]))
                for m_min in range(1, 7):
                    row = threshold_pair(rc_raw, rp_raw, m_min)
                    row["variant"] = "frequency_200s"
                    threshold_vars.append(row)
            if case in OTHER_T or (case in CORE and case.kind=="dft" and t==200):
                for m_min in range(1, 7):
                    row = threshold_pair(rc_raw, rp_raw, m_min)
                    row["variant"] = "temperature_200s"
                    threshold_vars.append(row)
            if case in CORE and t==200:
                for rawrow in raw:
                    if rawrow["cycle"]=="200" and rawrow["pulsed"]=="1":
                        phase = condense(rawrow,case,key+"_"+rawrow["delay_s"])
                        for m in range(2,10):
                            phase[f"C_V{m}"] = float(rawrow[f"V{m}"])
                        phases.append(phase)
                        phase_ratios.append(paired(c,phase))
                        if float(rawrow["delay_s"]) in (0.0, 1e-3, 1e-2, 0.1) or math.isclose(float(rawrow["delay_s"]), 1.-WIDTH):
                            for m_min in range(1, 7):
                                row = threshold_pair(rc_raw, rawrow, m_min)
                                row["variant"] = "phase_200s"
                                threshold_vars.append(row)
    tables.update({"history.csv":history,"exp1_benchmark.csv":main, "ratios.csv":comparisons,
                   "exp7_convergence_ablations.csv":controls,"sensitivity.csv":sensitivity,
                   "phase.csv":phases,"phase_ratios.csv":phase_ratios,
                   "cluster_counts.csv":counts, "rates.csv":[rates(t) for t in (573,773)],
                   "controller_ratios.csv":list(diagnostics()),
                   "thresholds.csv":thresholds,
                   "threshold_sensitivity.csv":threshold_sens,
                   "threshold_variants.csv":threshold_vars,
                   "threshold_ablations.csv":threshold_abls,
                   "threshold_history.csv":threshold_hist})
    if binding_scan:
        tables["binding_scan.csv"] = sorted(binding_scan, key=lambda row: row["Eb_eV"])
    if spacing:
        tables["spacing.csv"]=sorted(spacing,key=lambda row:row["f"])
    return tables

def describe(tables):
    reports("Original TR-BDF2 settings (macro rows rejected)",tables["controller_ratios.csv"],
            ("tag","state","N_Vcl_p","Vcl_pc","HV_pc","sw_pc","recomb_pct_p","recomb_pct_c"))
    reports("Revised LSODA endpoints",tables["ratios.csv"],
            ("tag","Vcl_pc","Icl_pc","HV_pc","sw_pc","sw_p","sw_c","recomb_pct_p","recomb_pct_c"))
    reports("LSODA samples versus equal-dose steady",tables["phase_ratios.csv"],
            ("tag","delay_s","C_V1_pc","Vcl_pc","HV_pc","sw_pc"))
    reports("Tolerance and bin checks",tables["sensitivity.csv"],
            ("case","grid","rtol","atol","Vcl_pc","HV_pc","sw_pc"))
    reports("Fixed duration, mean rate and pulse width",tables.get("spacing.csv",[]),
            ("case","f","shots","K_inst","gap_s","HV_pc","f_HV_pc","Icl_pc","sw_pc"))
    reports("Counting and volume comparison",tables["cluster_counts.csv"],
            ("tag","N_HV","fraction_11","strict_explicit","strict_upper","all_in_1e_14","all_in_1e_8"))
    reports("Clustered-vacancy inventory by minimum vacancy threshold (573 K, 1 Hz, 200 s)",
            [r for r in tables["thresholds.csv"] if r["time_s"]==200 and r["cutoff"]<=8],
            ("kind","cutoff","M_tot_p","M_tot_c","R_S","R_N"))
    reports("Source and kinetic scales (SI)",tables["rates.csv"],tuple(tables["rates.csv"][0]))
    print("\nMaximum balance or injection discrepancy")
    dataset = tables["exp1_benchmark.csv"]+tables["exp7_convergence_ablations.csv"]+tables["phase.csv"]
    print({k:max(d[k] for d in dataset) for k in
           ("cons_I","cons_V","cons_He","source_V_err","source_He_err")})

if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--write",action="store_true",help="regenerate derived CSV files")
    ap.add_argument("--available",action="store_true",help="inspect completed cases during a run")
    args = ap.parse_args()
    cases = CORE+OTHER_T+FREQ+CHECKS+GRIDS+ABLATIONS+BINDING_SCAN
    if args.available:
        cases = [c for c in cases if (STATES/(c.name+".csv")).exists()]
    tables = processed(cases)
    describe(tables)
    if args.write:
        if args.available:
            ap.error("--available is read-only")
        for name,rows in tables.items():
            write(DATA/name,rows)
