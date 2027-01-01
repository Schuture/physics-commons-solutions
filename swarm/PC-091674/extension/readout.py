"""Lab worksheet. Usage in PREDICTION.md. All counts are aggregate integers."""
import argparse
import csv
from fractions import Fraction as Q
from pathlib import Path
from math import sqrt
import folds as f
import camera_bins as cam
import forecast as g


def read_rows(path, labels, cols):
    with open(path,newline="",encoding="utf-8") as fp:
        rows=list(csv.reader(fp))
    if len(rows)!=len(labels):
        raise ValueError(f"{path} needs {len(labels)} rows")
    data=[]
    for row,label in zip(rows,labels):
        if row[0].strip()!=label or len(row)!=cols+1:
            raise ValueError(f"Expected row {label} with {cols} counts")
        v=[int(z) for z in row[1:]]
        if min(v)<0:
            raise ValueError("Counts must be nonnegative")
        data.append(v)
    return data


def mode_values(data, global_reset=False):
    w=g.correlated()[1] if global_reset else f.W
    counts=data[0]
    pilots=[sum(col) for col in f.transpose(data[1:])]
    off=[sum(n*f.ev(p,x) for n,x in zip(f.n_ref,f.nodes))/g.nt for p in f.P[1:]]
    est=f.add(off,f.mm([f.sub(f.scale(counts,Q(3,g.n0)),f.scale(pilots,Q(3,g.nt)))],w)[0])
    weights=[f.vnorm2(row) for row in w]
    slope=Q(9*g.N)*sum(z*(Q(x,g.n0**2)+Q(y,g.nt**2))
                       for x,y,z in zip(counts,pilots,weights))
    return est,slope


def camera_values(data):
    scene,shutter=data
    _,W,offset,lengths,*_=cam.estimator()
    est=f.add(offset,f.mm([f.scale(f.sub(scene,shutter),Q(2,g.N))],W)[0])
    slope=Q(4,g.N)*sum(z*(x+y) for z,x,y in zip(lengths,scene,shutter))
    return est,slope


def pretty(v,project=False):
    gain=sqrt(float(Q(24)/max(24,f.vnorm2(v)))) if project else 1
    return [round(float(z)*sqrt(d)*gain,7) for d,z in zip(f.D2,v)]


def main():
    if not __debug__:
        raise SystemExit("Assertions must be enabled")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode",type=Path)
    parser.add_argument("--camera",type=Path)
    parser.add_argument("--correlated",type=Path)
    parser.add_argument("--guard",type=int,choices=(100,500),
                        help="D8 recovered counts, silent interval in ns")
    args=parser.parse_args()
    if args.guard==500 and args.correlated:
        parser.error("D8 matched reset control uses 100 ns")
    price={None:1,100:Q("1.025"),500:Q("1.05")}[args.guard]
    if args.guard:
        print("D8 digital, ratios of Poisson-equivalent statistics with cap charged")
    labels=["scene","+1","+0.7","0","-0.7","-1"]
    counts=read_rows(args.mode,labels,8)
    raw,_,fallback=f.readout(counts)
    print("calibrated beta",pretty(raw,bool(args.guard)),"fallback",fallback)
    lin,slope=mode_values(counts)
    print("linear beta",pretty(lin),"mode slope statistic",float(price*slope))
    if args.camera:
        counts=read_rows(args.camera,["scene","shutter"],2*cam.B)
        lin2,slope2=camera_values(counts)
        print("camera beta",pretty(lin2),"camera variance times budget estimate",float(slope2))
        print("camera / mode slope ratio",float(slope2/(price*slope)) if slope else "undefined")
    if args.correlated:
        counts=read_rows(args.correlated,labels,8)
        lin3,slope3=mode_values(counts,True)
        print("global reset beta",pretty(lin3),"reset slope statistic",float(price*slope3))
        print("global reset / local slope ratio",float(slope3/slope) if slope else "undefined")


if __name__=="__main__":
    main()
