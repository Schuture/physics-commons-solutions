#!/usr/bin/env python3
"""Recount replayed success frames and compare to archived snapshot keys.

The MD engine takes measurements at full precision. Historical snapshot
analysis first wrote the box and positions at six significant figures.
The two measurement points are deliberately kept separate here.
"""
import argparse
from pathlib import Path
import subprocess
import tempfile
import zipfile

import analyze_ice0 as A


def historical_format(raw):
    """Default precision of save_xyz_box's C++ output stream."""
    return "".join(" ".join(format(float(x), ".6g") for x in line.split())+"\n"
                   for line in raw.decode("ascii").splitlines())


def success_keys(model):
    tag = A.SYSTEMS[model]["tag"]
    history = A.grouped(A.read_csv(f"ffs_{tag}_n1k_stage_stats.csv"),lambda r:r["stage"])
    keys = {}
    for stage, rows in history.items():
        j = 0
        for i,r in enumerate(rows):
            if r["succ"]:
                keys[stage,i] = f"s{stage}_{j}.xyz"
                j += 1
    return keys


MAPPING = {"N":"N","N_core":"n_I1_max","N_shell":"n_shell_I1",
           "iso5":"n_iso5","iso5_core":"n_iso5_core","iso5_shell":"n_iso5_int",
           "iso5_outside":"n_iso5_outside","ring":"n_I0_ring","ring_core":"n_I0_ring_core",
           "ring_shell":"n_I0_ring_int","q12":"n_I0_Q12","q12_shell":"n_I0_Q12_int",
           "q12_core":"n_I0_Q12_core","qt08":"n_I0_qt08","qt08_shell":"n_I0_qt08_int",
           "qt08_core":"n_I0_qt08_core","Qmax":"n_Q12_max","c0":"n_c0_Q12_max"}


def compare(model,engine,folder):
    tag = A.SYSTEMS[model]["tag"]
    hist = {r["path"]:r for r in A.read_csv(f"snaps_{tag}_all.csv")}
    lookup = success_keys(model)
    ledger = A.grouped(A.read_csv(folder/"frames.csv"),lambda r:(r["stage"],r["trial"]))
    successes = [r for r in A.read_csv(folder/"stage_stats.csv") if r["succ"]]
    keys, cases = [], []
    with tempfile.TemporaryDirectory(dir=Path.cwd()) as work:
        wd = Path(work)
        with zipfile.ZipFile(folder/"crossings.zip") as zf:
            A.check(len(zf.namelist())==len(successes),"unexpected success count")
            for row in successes:
                s,i = row["stage"],row["trial"]
                name = f"s{s}_trial{i}.xyz"
                key = lookup[s,i]
                raw = zf.read(name)
                (wd/name).write_bytes(raw)
                keys.append(name)
                if key in hist:
                    (wd/("round_"+name)).write_text(historical_format(raw))
                    keys.append("round_"+name)
                cases.append((s,i,name,key,row))
        (wd/"input.csv").write_text("path\n"+"\n".join(keys)+"\n")
        subprocess.run([str(engine),"--mode","analyze","--threads","1","--model",model,
                        "--cfg","input.csv","--out","output.csv"],cwd=wd,check=True)
        stats = {r["path"]:r for r in A.read_csv(wd/"output.csv")}
    result = []
    for s,i,name,key,row in cases:
        end = ledger[s,i][-1]
        full = stats[name]
        for a,b in MAPPING.items():
            A.check(end[a]==full[b],f"{model} {name} {a} differs at full precision")
        diff = []
        if key in hist:
            archived = hist[key]
            reduced = stats["round_"+name]
            for k,v in archived.items():
                if k=="path":
                    continue
                if v!=full[k]:
                    diff.append(k)
                A.check(v==reduced[k],f"{model} {key} {k} differs after historical rounding")
        result.append(dict(model=model,stage=s,trial=i,root=row["root"],selected=row["selected"],
                           xyz=name,archive_key=key if key in hist else "",
                           archived_fields_checked=len(hist[key])-1 if key in hist else 0,
                           changed_by_rounding=" ".join(diff),
                           full_Qmax=end["Qmax"],historical_Qmax=hist[key]["n_Q12_max"] if key in hist else "",
                           esurf_iso5=A.frame_E(end,"iso5",A.SYSTEMS[model]["upper"])))
    return result


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("engine",type=Path,help="compiled water_ice0.cpp")
    opt = ap.parse_args()
    results = []
    for model,meta in A.SYSTEMS.items():
        part = compare(model,opt.engine.resolve(),A.DATA/"replay"/meta["prefix"])
        count = sum(bool(r["archive_key"]) for r in part)
        changed = sum(bool(r["changed_by_rounding"]) for r in part)
        print(model,len(part),"successful endpoints,",count,"archived snapshots matched,",changed,
              "sensitive to coordinate rounding")
        results.extend(part)
    A.save_csv("crossing_match",results)
