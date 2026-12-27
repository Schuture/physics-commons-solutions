#!/usr/bin/env python3
"""Matched tests for the KA cutoff and the stable IPL12 PW estimate.

The default reads shipped check tables. --run BINARY regenerates these small
supplementary samples, independent of the main regression.
"""
import os
for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[key] = "1"
import argparse
from pathlib import Path
import subprocess
import tempfile
import numpy as np
import pandas as pd
from build_tables import ROOT, arguments, jobs, snapshots, collect

KA=(80000,81000,82000)
ALL_KA=tuple(i for s,n,i in jobs() if s["model"]=="KALJ" and n==1024)
STABLE=(16000,16001,16002,16003)
SETTINGS={
    "cap2": (KA,{"--omega_max":"2.0"}),
    "cap4": (KA,{"--omega_max":"4.0"}),
    "grid17": (ALL_KA,{"--grid_m":"17"}),
    "density101": (STABLE,{"--rho":"1.01","--do_phm":"0"}),
    "hold6000": (STABLE,{"--eq_sweeps":"6000","--do_phm":"0"}),
}


def generate(binary,source,checks,requested):
    checks.mkdir(exist_ok=True,parents=True)
    with tempfile.TemporaryDirectory(dir=checks) as temp:
        path=Path(temp)
        for i, block in snapshots(source/"minima.txt.gz"):
            if i in ALL_KA:
                (path/str(i)).write_bytes(block)
        for name in requested:
            seeds,overrides=SETTINGS[name]
            subset=[t for t in jobs() if t[2] in seeds]
            for s,n,i in subset:
                base=arguments(s,n,i)
                opts=dict(zip(base[::2],base[1::2]))
                opts.update(overrides)
                if i in ALL_KA:
                    opts["--minimum"]=str(path/str(i))
                else:
                    opts["--dump"]=str(path/str(i))
                flat=[v for kv in opts.items() for v in kv]
                subprocess.run([str(binary.resolve()),*flat,"--out",str(path/str(i))], check=True)
            collect(path,path,checks/name,subset)


def read(path):
    return pd.read_csv(path,sep="\t",float_precision="round_trip")


def grid_check(main, modes, summary, checks, out):
    """Change only the KA seeding grid, using identical coordinates and w0."""
    from analyze_11568 import mode_weight, beta_and_se, save
    from regression import evaluate
    cfg = read(checks/"grid17"/"configs.tsv")
    dense = read(checks/"grid17"/"modes.tsv")
    base = main[(main.model=="KALJ") & (main.N==1024)].set_index("seed")
    assert cfg.seed.is_unique and set(cfg.seed)==set(base.index)
    assert cfg.grid.eq(17).all() and cfg.omega_max.eq(3.2).all()
    assert np.allclose(cfg.eIS, base.loc[cfg.seed, "eIS"], rtol=0., atol=1e-11)
    assert np.array_equal(cfg.EH2_ok,base.loc[cfg.seed,"EH2_ok"])
    assert set(dense.seed).issubset(set(cfg.seed)) and dense.gn.le(1e-5).all()
    assert np.array_equal(dense.groupby("seed").size().reindex(cfg.seed,fill_value=0),cfg.n_phm)
    assert (cfg.nconv+cfg.nfail+cfg.nearly==cfg.grid**2*cfg.EH2_ok).all()
    rows,counts=[],[]
    alt=summary.copy()
    for j,s in summary[summary.model=="KALJ"].iterrows():
        sub=cfg[(cfg.Tp==s.Tp)&(cfg.EH2_ok==1)]
        ids=sub.seed.to_numpy()
        ref,_,_,n,m=mode_weight(ids,modes[modes.seed.isin(ids)],s.w0)
        q,_,band,a,b=mode_weight(ids,dense[dense.seed.isin(ids)],s.w0)
        assert ref["n_modes"]==s.n_modes and ref["n_cum"]==s.n_cum
        beta,se=beta_and_se(band.omega.to_numpy(),band.seed.to_numpy(),ids,.15*s.w0,.5*s.w0)
        rows.append(dict(Tp=s.Tp,w0=s.w0,band12=sum(m),band17=sum(b),cum12=sum(n),cum17=sum(a),
                         tail17=int((band.omega>2.).sum()),beta17=beta,se17=se,
                         changed=int((m!=b).sum()),starts17=17**2*len(ids),failed17=sub.nfail.sum()))
        for i,seed in enumerate(ids):
            counts.append(dict(Tp=s.Tp,seed=seed,band12=m[i],band17=b[i],cum12=n[i],cum17=a[i]))
        for key in ("n_qlm","Ag4_dl"):
            alt.loc[j,key]=q[key]
    fits,folds,preds,slopes=[],[],[],[]
    evaluate(alt,"grid17",fits,folds,preds,slopes)
    for label, data in (("check",rows),("counts",counts),("fits",fits),("folds",folds),("slopes",slopes)):
        save(data,out/("grid_"+label+".tsv"))


def reduce(source,checks,summary,out):
    main=read(source/"configs.tsv")
    rates=read(source/"gamma.tsv")
    modes=read(source/"modes.tsv")
    counts=[]
    for seed in KA:
        row=main[main.seed==seed].iloc[0]
        v=summary[(summary.model=="KALJ")&(summary.Tp==row.Tp)].iloc[0]
        base=modes[modes.seed==seed]
        for key in ["cap2","main","cap4","grid17"]:
            path=source if key=="main" else checks/key
            c=read(path/"configs.tsv")
            c=c[c.seed==seed].iloc[0]
            m=read(path/"modes.tsv")
            m=m[m.seed==seed]
            assert abs(c.eIS-row.eIS)<1e-10
            err=np.nan
            if key!="grid17":
                ref=base[base.omega<=c.omega_max]
                rep=m[m.omega<=row.omega_max]
                assert np.array_equal(ref.start.to_numpy(),rep.start.to_numpy())
                err=max(abs(ref.omega.to_numpy()-rep.omega.to_numpy()), default=0.)
                assert err < 1e-7
            band=m[(m.N_eff>=3)&(m.omega>=.15*v.w0)&(m.omega<=.5*v.w0)]
            counts.append(dict(Tp=c.Tp,seed=seed,check=key,grid=c.grid,cap=c.omega_max,hi=.5*v.w0,
                               n_out=len(m),band=len(band),above2=int((band.omega>2).sum()),
                               failed=c.nfail,max_common_diff=err))
    results=[]
    for name in ("main","density101","hold6000"):
        c=main if name=="main" else read(checks/name/"configs.tsv")
        gam=rates if name=="main" else read(checks/name/"gamma.tsv")
        for seed in STABLE:
            r=c[c.seed==seed].iloc[0]
            assert r.EH2_ok==r.min_ok==1 and r.N==1024 and r.Tp==.03
            g=gam[(gam.seed==seed)&(gam.omega>=.4)&(gam.omega<=1.2)]
            assert len(g)==41
            results.append(dict(check=name,seed=seed,rho=r.rho,hold=6000 if name=="hold6000" else 2000,
                                eIS=r.eIS,G_xy=r.G_xy,B3_pw=r.B3_pw_avg,B3_pw_xy=r.B3_pw_xy,
                                B3=np.mean(g.eta04/g.omega**3)))
    out.mkdir(parents=True,exist_ok=True)
    grid_check(main,modes,summary,checks,out)
    frames=pd.DataFrame(results)
    means=frames.groupby("check",sort=False)[["eIS","G_xy","B3","B3_pw","B3_pw_xy"]].mean()
    print(means.to_string())
    print(pd.DataFrame(counts).to_string(index=False))
    for key,frame in [("cutoff_check",pd.DataFrame(counts)),("preparation_check",frames),
                      ("preparation_means",means.reset_index())]:
        frame.to_csv(out/(key+".tsv"),sep="\t",index=False,float_format="%.12g",na_rep="NA")


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--run",type=Path,help="compiled sim_glass2d executable")
    p.add_argument("--source",type=Path,default=ROOT/"data")
    p.add_argument("--checks",type=Path,default=ROOT/"controls")
    p.add_argument("--summary",type=Path,default=ROOT/"summary_PC011568.tsv")
    p.add_argument("--out",type=Path,default=ROOT/"tables")
    p.add_argument("--only",nargs="+",choices=tuple(SETTINGS),help="regenerate only, skip reduction")
    args=p.parse_args()
    if args.run:
        generate(args.run,args.source,args.checks,args.only or list(SETTINGS))
    if not args.only:
        reduce(args.source,args.checks,read(args.summary),args.out)
