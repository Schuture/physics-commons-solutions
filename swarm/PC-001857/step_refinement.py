#!/usr/bin/env python3
"""Small strain-resolution diagnostic on IDs 0 and 1 in each N=400 ensemble."""
import argparse
import csv
from pathlib import Path
import subprocess
import tempfile
import json
import statistics
from generate import manifest, command
from extract_and_eval import load_lbl, top5


def run(exe, data, work, count=2):
    comparisons = []
    for name, row in manifest().items():
        if row["N"] != "400":
            continue
        dg = float(row["dgamma"])
        row["n_cfg"] = str(count)
        row["dgamma"] = format(.5*dg, ".12g")
        subprocess.run(command(exe, work, name, row, data), check=True)
        for i in range(count):
            base, fine = (load_lbl(root/name/f"c{i}.lbl") for root in (data,work))
            if (data/name/f"c{i}.cfg").read_bytes() != (work/name/f"c{i}.cfg").read_bytes():
                raise ValueError("replay started from different coordinates")
            for s in "pm":
                a,b = base["gd1_"+s], fine["gd1_"+s]
                pair = dict(glass=name, cfg_id=i, sign=1 if s=="p" else -1,
                            step=dg, half_step=dg/2, drops=base["nd_"+s], drops_half=fine["nd_"+s],
                            first=a, first_half=b, change_in_steps=None, overlap=None)
                if min(a,b)>0:
                    # Fraction of the 20 highest residuals also selected at the finer step.
                    one,two = (top5(z["d2_cycle1_"+s][None,:])[0] for z in (base,fine))
                    pair.update(change_in_steps=round(abs(a-b)/dg,8),
                                overlap=float((one & two).sum()/one.sum()))
                comparisons.append(pair)
    return comparisons


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data",type=Path,default=Path("data"))
    p.add_argument("--exe",default="./gen_aqs")
    p.add_argument("--out",type=Path,default=Path("."))
    args = p.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    with tempfile.TemporaryDirectory(dir=args.out) as folder:
        rows=run(args.exe,args.data,Path(folder))
    with (args.out/"step_refinement.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    common=[r for r in rows if r["change_in_steps"] is not None]
    info = dict(signs=len(rows), with_event=sum(r["drops"]>0 for r in rows),
                with_event_half=sum(r["drops_half"]>0 for r in rows),
                total_drops=sum(r["drops"] for r in rows), total_drops_half=sum(r["drops_half"] for r in rows),
                event_both_grids=len(common),
                first_within_one_step=sum(r["change_in_steps"]<=1 for r in common),
                median_top5_overlap=statistics.median(r["overlap"] for r in common))
    print(json.dumps(info,indent=2))
    (args.out/"step_refinement.json").write_text(json.dumps(info,indent=2)+"\n")


if __name__=="__main__":
    main()
