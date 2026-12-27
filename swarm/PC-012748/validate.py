#!/usr/bin/env python3
"""Read-only checks of the posted experiments. Requires only Python 3.9+.

The first pass recomputes every derived table. A separate pass uses direct
sums over the named bins to check inventories and source/loss accounting.
The independent kinetic replay itself is in verify_ref.py.
"""
import json
import math
from pathlib import Path
from analyze_results import (CORE, OTHER_T, FREQ, GRIDS, CHECKS, DATA, WIDTH,
                             processed, load, read, endpoint, measure)
from run_review import original_checks

ROOT = Path(__file__).resolve().parent
if not __debug__:
    raise SystemExit("Use a standard Python interpreter with assertions enabled.")


def near(x, y, rel=2.e-11, ab=0.):
    assert math.isclose(float(x), float(y), rel_tol=rel, abs_tol=ab), (x, y)


def table_check(name, rows):
    saved = read(DATA/name)
    assert len(saved) == len(rows) > 0, name
    for i,(s,r) in enumerate(zip(saved,rows),2):
        assert list(s) == list(r), name
        for k,v in r.items():
            if v is None or isinstance(v,str):
                assert s[k] == ("" if v is None else v), (name,i,k)
            else:
                try:
                    near(s[k], v)
                except AssertionError as exc:
                    raise AssertionError((name,i,k,s[k],v)) from exc


def inventories(case, rows):
    """Sum raw explicit populations with independent parsing, including tails."""
    maximum = 0.
    a = 0.287e-9
    omega = a*a*a/2.
    seen = set()
    for r in rows:
        i = int(r["cycle"])
        p = int(r["pulsed"])
        key = (p,i,r["delay_s"])
        assert key not in seen, (case.name,key)
        seen.add(key)
        assert 0 < i <= round(case.duration*case.f)
        assert p in [0,1] and int(r["n_steps"])>0
        assert float(r["min_y"])>=-10.*case.atol
        z = {k:float(r[k]) for k in case.columns}
        assert min(z.values()) >= -10.*case.atol
        m = measure(r,"check")
        ic = z["tail_MI"]
        vc = z["tail_MV"]
        hv = z["tail_VHV"]
        helium = z["tail_HeHV"]
        nc = z["tail_NV"]
        nh = z["tail_NHV"]
        strict = 0.
        for k,x in z.items():
            if k.startswith("V"):
                if k != "V1":
                    vc += x*int(k[1:])
                    nc += x
            elif k.startswith("I") and k[1:].isdigit():
                ic += x*int(k[1:])
            elif k.startswith("He"):
                h,sep,v = k[2:].partition("V")
                helium += x*int(h)
                if sep:
                    hv += x*int(v)
                    nh += x
                    if int(v)>1 and int(h)>1:
                        strict += x
        if nc > case.atol and vc > case.atol:
            near(nc,m["N_Vcl"])
            near(vc,m["M_Vcl"])
        else:
            assert m["N_Vcl"] is None
        near(nh,m["N_HV"])
        near(strict,m["N_HV_strict"],ab=1.e-12)
        near(omega*(vc+hv),m["swelling"])
        near(m["recomb_pct"],100*z["R_IV"]/(z["R_IV"]+z["S_V"]))
        dose = 4.2e-8*i/case.f
        inj = 0.327*dose/omega
        gas = (0. if case.kind=="noHe" else 8.8e-6)*dose/omega
        for value,expected in (
                (z["Inj_I"],inj), (z["Inj_V"],inj), (z["Inj_He"],gas),
                (ic+z["S_I"]+z["R_IV"],z["Inj_I"]+z["TM"]),
                (z["V1"]+vc+hv+z["S_V"]+z["R_IV"],z["Inj_V"]+z["TM"]),
                (helium+z["S_He"], z["Inj_He"])):
            maximum = max(maximum,abs(value-expected)/max(1.,expected))
    assert maximum<1e-6, (case.name,maximum)
    end = round(case.duration*case.f)
    for i in ([1,10,100,199,200] if case.f==1 else [1])+[end]:
        endpoint(rows,i,0)
        endpoint(rows,i,1)
    return maximum


def controllers(tables):
    jobs = {j["tag"]:j for j in original_checks()}
    raw = read(DATA/"controller_checks.csv")
    assert [r["tag"] for r in raw] == list(jobs), "Missing or out-of-order replay"
    for r in raw:
        j = jobs[r["tag"]]
        for k in ("T0","tau_p","t_off","K_avg","rtol","atol","pulsed",
                  "force_exact","he_appm_dpa","Eb_He1V1"):
            near(r[k],j[k])
        near(r["t_end"],j["total_time"])
        near(r["dpa"],j["K_avg"]*math.ceil(j["total_time"]))
        if j["force_exact"]:
            assert int(r["n_macro"])==0
            assert int(r["n_exact"])==math.floor(j["total_time"])*j["pulsed"]
        else:
            assert int(r["n_macro"])>0
    lookup={r["tag"]:r for r in tables["controller_ratios.csv"]}
    rejected=lookup["noHe_200_macro_p"]
    assert rejected["N_Vcl_p"] < rejected["atol"] and rejected["state"]=="REJECT_MACRO"
    for tag,field,target in (("noHe_200_cycles_p","sw_pc",7.943e-6),
                              ("noHe_200_tight_p","sw_pc",8.174e-6),
                              ("noHe_200_cycles_1ms","sw_pc",3.102),
                              ("noHe_200_cycles_10ms","sw_pc",1.869),
                              ("dft_1000_cycles_p","Vcl_pc",2.903e-6),
                              ("xol_1000_cycles_p","Vcl_pc",2.946e-6),
                              ("xol_200_macro_p","sw_pc",.7608),
                              ("xol_1000_macro_p","sw_pc",1.492)):
        near(lookup[tag][field],target,rel=.005)
    print(f"Checked {len(jobs)} original-controller runs, with macro rows rejected.")


def bdf_tests(states):
    rows = read(DATA/"bdf_check.csv")
    stored = {(r["case"],r["sample"]):r for r in rows}
    assert len(stored)==len(rows)
    errors = {}
    for case in CORE+OTHER_T:
        cycles = [200] if case.duration==200 else [200,1000]
        for r in states[case.name]:
            i = int(r["cycle"])
            p = int(r["pulsed"])
            if i not in cycles and not (p and i==1):
                continue
            label = f"cycle_{i}_{r['delay_s']}" if p else f"continuous_{i}"
            row = stored.pop((case.name,label))
            assert row["initial"]==("zero" if not p or i==1 else f"LSODA_cycle_{i-1}")
            near(row["t"],r["t_end"])
            summary = measure(r,"reference")
            for k in ("C_I1","C_V1","C_He1","N_Icl","N_Vcl","N_HV","N_HV_strict","swelling"):
                ref = summary[k]
                x = float(row[k+"_BDF"])
                assert math.isfinite(x)
                if ref is None:
                    assert not row[k+"_LSODA"] and not row[k+"_err"]
                    assert abs(x) < 1.
                    continue
                near(row[k+"_LSODA"],ref)
                if ref>1. or k=="swelling":
                    err = abs(x/ref-1)
                    near(row[k+"_err"],err,ab=1.e-11)
                    errors[k] = max(errors.get(k,0.),err)
                else:
                    assert not row[k+"_err"] and abs(x-ref)<1.
    assert not stored
    print(f"Checked {len(rows)} independent BDF samples. Maximum relative differences")
    for k,v in errors.items():
        print(f"  {k:<16s} {v:.4g}")
    assert {"N_Vcl","N_HV","swelling","N_HV_strict"} <= set(errors)
    for k in errors:
        assert errors[k]<0.001, (k,errors[k])


def review_values(tables):
    endpoints = {r["tag"]:r for r in tables["ratios.csv"]}
    phase = {r["tag"]:r for r in tables["phase_ratios.csv"]}
    assert len(phase)==30
    for t,v in (("0.001",2.9354),("0.01",1.7714),("0.999999",8.1709e-6)):
        near(phase["noHe_"+t]["sw_pc"],v,rel=5.e-4)
    for case in CORE:
        tag=f"s1_{case.kind}_T573_f1_puls"
        r=endpoints[tag]
        near(r["dpa"],8.4e-6)
        near(r["delay_s"],.999999)
        assert r["recomb_pct_p"]<1 and r["recomb_pct_c"]<1
        want = {"dft":7.68386, "xol":.76886,"noHe":8.1709e-6}
        near(r["sw_pc"],want[case.kind],rel=5.e-4)
        print(tag,"S(p)/S(c) = %.7g" % r["sw_pc"])
        if case.kind != "noHe":
            later=endpoints[f"s1_{case.kind}_T573_f1_1000_puls"]
            near(later["Vcl_pc"],3.e-6, rel=.05)
            assert later["sw_pc"]>1
            print(f'  1000 s N_Vcl(p)/N_Vcl(c) = {later["Vcl_pc"]:.7g}')
    for t in (573,773):
        tag=f"s1_dft_T{t}_f1_"
        cnt={r["tag"]:r for r in tables["cluster_counts.csv"]}
        assert cnt[tag+"puls"]["N_HV"] > cnt[tag+"cont"]["N_HV"]
        assert cnt[tag+"puls"]["strict_explicit"]>cnt[tag+"cont"]["strict_upper"]
        lookup={r["tag"]:r for r in tables["history.csv"]}
        for mode in ("c","p"):
            timeline=[lookup[f"dft_T{t}_f1_{i}_{mode}"]["N_HV"] for i in (1,100,200)]
            assert timeline[0] < timeline[1] < timeline[2]
    series=tables["spacing.csv"]
    assert len(series)==len(FREQ)+1
    for r in series:
        near(r["K_inst"]*WIDTH*r["shots"],8.4e-6)
        near((r["gap_s"]+WIDTH)*r["shots"],200.)
        near(r["N_HV_c"],series[0]["N_HV_c"])
        near(r["f_HV_pc"],r["f"]*r["N_HV_p"]/r["N_HV_c"])
    print("Checked equal dose and duration at", [r["f"] for r in series], "Hz.")
    checks = {r["case"]:r for r in tables["sensitivity.csv"]}
    for key in ("sw_pc","HV_pc","Vcl_pc"):
        for change,before,after in (("tolerance","loose_",""), ("grid","loose_","larger_")):
            deltas = [abs(checks[after+c.name][key]/checks[before+c.name][key]-1)
                      for c in CORE if checks[c.name][key] is not None]
            print(f"{key} max relative change with {change} = {max(deltas):.4g}")
            assert max(deltas)<.001
    meta = json.loads((ROOT/"result.json").read_text())
    assert meta["id"]=="PC-012748" and meta["verdict"]=="partial"
    for tag,fields in meta["endpoints"].items():
        for field,x in fields.items():
            near(endpoints[tag][field],x,rel=.0005)
    assert set(meta["endpoints"])=={k for k in endpoints if "_T573_f1_" in k}


def main():
    cases = CORE+OTHER_T+FREQ+CHECKS+GRIDS
    states={case.name:load(case) for case in cases}
    residuals={c.name:inventories(c,states[c.name]) for c in cases}
    worst=max(residuals.values())
    main_error=max(residuals[c.name] for c in CORE)
    print(f"Maximum 573 K, 1 Hz main-case residual = {main_error:.4g}")
    print(f"Checked {len(cases)} cases, {sum(map(len,states.values()))} states.")
    print(f"Maximum normalized source or inventory residual = {worst:.4g}")
    tables=processed(cases)
    for name,rows in tables.items():
        table_check(name,rows)
    print(f"Reconstructed {len(tables)} derived tables from saved data.")
    controllers(tables)
    bdf_tests(states)
    review_values(tables)
    print("Saved-data checks passed.")


if __name__=="__main__":
    main()
