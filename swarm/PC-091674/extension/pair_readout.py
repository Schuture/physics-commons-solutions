"""Blinded order tests and two-coordinate HOM worksheet. Python 3.10+.

Keep 'draw' and its file on a separate source controller until unblinding.
Use 'observe' in real time. The lab must witness or independently archive
each decision before releasing the next round. A CSV is not tamper-evident.
See LAB.md for protocol, count units, operating ranges and examples.
"""
import argparse
import csv
import math
import os
from pathlib import Path
from fractions import Fraction as Q
from secrets import randbits
from pair_test import bin_upper
from tilt_table import TARGET, ROUNDS, P_SEP

MODES={"square":(100,82,Q("0.664")),
       "pulse":(200,168,Q("0.726")),
       "affine":(200,171,Q("0.748")),
       "short":(200,168,Q("0.740195")),
       "robust":(ROUNDS,TARGET,P_SEP)}
DISK=("square","pulse","affine")


def decision(first,second,tie):
    if min(first,second)<0 or tie not in (0,1):
        raise ValueError("Nonnegative counts and a binary tie bit required.")
    return 1 if first>second else (2 if first<second else 1+tie)


def decision_check(rows,mode):
    if len(rows)>MODES[mode][0]:
        raise ValueError("Extra decisions.")
    for k,row in enumerate(rows,1):
        i,a,b,tie,answer=row
        if i!=k or decision(a,b,tie)!=answer:
            raise ValueError("Unordered or inconsistent decision.")
    return rows


def read_csv(path):
    with open(path,encoding='ascii',newline='') as fp:
        return [tuple(map(int,r)) for r in csv.reader(fp)]


def draw(mode,path):
    n=MODES[mode][0]
    with open(path,'x',encoding="ascii") as fp:
        for k in range(1,n+1):
            print(k,randbits(1)+1,sep=',',file=fp)
    print("Private source file created. Keep it off the analyzer until all rounds are complete.")


def observe(mode,path,i,first,second):
    if i==1:
        rows=[]
    else:
        rows=decision_check(read_csv(path),mode)
    if len(rows)!=i-1 or i>MODES[mode][0]:
        raise ValueError("Record each round exactly once, in sequence.")
    tie=randbits(1)
    answer=decision(first,second,tie)
    with open(path,'x' if i==1 else 'a',encoding="ascii") as fp:
        print(i,first,second,tie,answer,sep=',',file=fp)
        fp.flush()
        os.fsync(fp.fileno())
    print("round",i,"diagonal batch" if mode in DISK else "broad batch",answer,"archive before continuing")


def summarize(mode,rows,private):
    n,threshold,p=MODES[mode]
    if len(private)!=n or len(rows)!=n:
        raise ValueError("Unblind only after all scheduled decisions.")
    if any(i!=k or x not in (1,2) for k,(i,x) in enumerate(private,1)):
        raise ValueError("Malformed hidden order file.")
    decision_check(rows,mode)
    wins=sum(r[4]==t[1] for r,t in zip(rows,private))
    # Extra allowance for the optional quadrature in D4.
    size=min(Q(1),bin_upper(wins,p,n)+(Q(1,10**18) if mode=="short" else 0))
    counts=[[r[1+(t[1]-1 if broad else 2-t[1])] for r,t in zip(rows,private)]
            for broad in (False,True)]
    return wins,threshold,size,counts


def dose_lower(mode,wins):
    """99% lower bounds for the average conditional win chance and camera dose.
    See AFFINE.md. The two fixed likelihood ratios are averaged, never selected.
    """
    from camera_witness import sqrt_up
    if mode not in DISK:
        raise ValueError("Only for the three disk trials.")
    rounds=MODES[mode][0]
    if not 0<=wins<=rounds:
        raise ValueError("Invalid number of wins.")
    a,b=0,100000
    while b-a>1:
        k=(a+b)//2
        p=Q(k,100000)
        if 2**wins/(1+p)**rounds+5**wins/(1+4*p)**rounds>=200*Q(1000001,1000000):
            a=k
        else:
            b=k
    p=Q(a,100000)
    if p<=Q(1,2):
        return p,0
    if mode=="square":
        h=sqrt_up(Q("4.788e-8"))+Q("0.0001")+Q(".0002")/Q("1.9996")
        x=Q("1.0001")*h*h+Q("1e-8")/Q(".9999")
    else:
        x=Q("3.776e-7") if mode=="pulse" else Q("4.702e-7")
        x=x/(1-x/200)
    # Largest certified multiple in hundredths, 8 is the exponential-series domain.
    a,b=0,math.ceil(8/(6000*x))
    while b-a>1:
        k=(a+b)//2
        u=6000*x*k/8
        q=sum((-u)**j/math.factorial(j) for j in range(12))
        if q>0 and q**8>1-(2*p-1)**2:
            a=k
        else:
            b=k
    return p,a


def score(mode,path,key):
    wins,cutoff,p,counts=summarize(mode,read_csv(path),read_csv(key))
    print("correct",wins,"of",MODES[mode][0],"threshold",cutoff,
          "reached" if wins>=cutoff else "not reached")
    print("one-sided null tail bound rounded up",str(Q(math.ceil(p*10**12),10**12)))
    names=("axial","diagonal") if mode in DISK else ("narrow","broad")
    for label,column in zip(names,counts):
        mean=Q(sum(column),len(column))
        var=sum((x-mean)**2 for x in column)/(len(column)-1)
        print(label,"mean",float(mean),"sample variance",float(var))
    if mode in DISK:
        prob,units=dose_lower(mode,wins)
        print("Primary trial only, under the registered source assumptions")
        print("99% lower bound on average conditional win probability",prob)
        print("Corresponding ideal-camera dose ratio lower bound",
              "%d.%02d"%(units//100,units%100))


def two_coordinates(n,nr,y1,y2,cs,cr):
    # y1 and y2 sum (s1+s2)/2 over separate halves; cs and cr
    # count split events on retained pairs only.
    if not 0<=n<=22_000_000 or not 0<=nr<=17_300_000:
        raise ValueError("Fixed-budget mode requires 22,000,000 and 17,300,000 incident pairs.")
    N,M=14_000_000,11_000_000
    if n<N or nr<M:
        return (0.,0.),True
    if not (abs(y1)<=N//2 and abs(y2)<=N//2 and 0<=cs<=N and 0<=cr<=M):
        raise ValueError("Invalid full-pair totals.")
    d=.05
    t1=2*y1*math.exp(.5)/(d*N)
    t2=2*y2*math.exp(.5)/(d*N)
    vhat=3*(cs/N-cr/M)/(.9975*d*d)
    return (math.sqrt(3)*(t1+t2)/2,math.sqrt(5)*(3*(t1*t2+vhat)-1)/2),False


def test():
    assert dose_lower("affine",171)==(Q(".76147"),113)
    assert dose_lower("affine",196)==(Q(".93122"),482)
    assert dose_lower("affine",191)==(Q(".89045"),333)
    assert dose_lower("affine",199)==(Q(".95864"),652)
    assert dose_lower("square",82)==(Q(".67458"),116)
    assert dose_lower("pulse",168)==(Q(".74325"),119)
    for mode,(n,k,p) in MODES.items():
        labels=[(i,i%2+1) for i in range(1,n+1)]
        data=[]
        for i,j in labels:
            a=j if i<=k else 3-j
            c1,c2=(3,1) if a==1 else (1,3)
            if i%3==0:
                c1=c2=2
            data.append((i,c1,c2,a-1,a))
        wins,target,size,counts=summarize(mode,data,labels)
        assert wins==target and size<Q("0.000515")
        assert sum(counts[0])+sum(counts[1])==4*n
    assert two_coordinates(0,0,0,0,0,0)[1]
    z,fallback=two_coordinates(14_000_000,11_000_000,0,0,28_000,22_000)
    assert not fallback and z==(0.,-math.sqrt(5)/2)
    print("blind-decision and HOM worksheet tests passed (constructed counts, not data)")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    cmds=parser.add_subparsers(dest="cmd",required=True)
    for name in ["draw","observe","score"]:
        s=cmds.add_parser(name)
        s.add_argument("mode",choices=MODES)
        s.add_argument("file",type=Path)
        if name=="observe":
            for p in ("round","first","second"):
                s.add_argument(p,type=int)
        if name=="score":
            s.add_argument("key",type=Path)
    s=cmds.add_parser("estimate")
    for name in ("scene_full","reference_full","sum1","sum2","scene_split","reference_split"):
        s.add_argument(name,type=int)
    args=parser.parse_args()
    if args.cmd=="draw":draw(args.mode,args.file)
    if args.cmd=="observe":observe(args.mode,args.file,args.round,args.first,args.second)
    if args.cmd=="score":score(args.mode,args.file,args.key)
    if args.cmd=="estimate":
        val,flag=two_coordinates(args.scene_full,args.reference_full,args.sum1,
                               args.sum2,args.scene_split,args.reference_split)
        print("normalized coefficients",val,"fallback",flag)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Use Python with assertions enabled.")
    main()

