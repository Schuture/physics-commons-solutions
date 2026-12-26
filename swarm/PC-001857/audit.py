#!/usr/bin/env python3
"""Check per-step event decisions and reconstruct first-event labels from snapshots."""
import argparse
import csv
import json
import struct
from pathlib import Path
import os

for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[var] = "1"

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from extract_and_eval import load_cfg, load_lbl, manifest, outcomes, top5, EVENT, MIXED


def check(condition, *why):
    if not condition:
        raise ValueError(why)


def historical(source):
    """The input is a four-column projection of the posted metadata."""
    records = []
    with open(source) as f:
        for row in csv.DictReader(f):
            fields = ("glass","cfg_id","gd1_p","gd1_m")
            records.append({k:row[k] for k in fields})
    old = pd.DataFrame(records)
    dg = np.where(old.glass=="HARM2D", .0005, .001)
    p = old.gd1_p.astype(float)
    m = old.gd1_m.astype(float)
    step1 = (p==dg) | (m==dg)
    low = (old.glass=="PIPL_lo") & (p>0) & (m>0)
    return dict(n=len(old), first_any=int(step1.sum()), low_both=int(low.sum()),
                low_both_with_first=int((low & step1).sum()),
                low_both_ids=list(map(int,old.cfg_id[low]))), old


def vec(x, g, L, i, j):
    d = x[j] - x[i]
    shift = np.rint(d[:,1] / L)*L
    d[:,1] -= shift
    d[:,0] -= g*shift
    d[:,0] -= L*np.rint(d[:,0]/L)
    return d


def half_pairs(x,g,L,rc):
    # Work in an unsheared square to find a superset. A vector r maps
    # to r - gamma*r_y*xhat, of norm at most (1+|gamma|)*|r|.
    u = x.copy()
    u[:,0] -= g*u[:,1]
    tree = cKDTree(u % L, boxsize=L)
    i,j = tree.query_pairs((1+abs(g))*rc+1.e-12, output_type="ndarray").T
    d = vec(x,g,L,i,j)
    keep = np.sum(d*d,axis=1) < rc**2
    return i[keep], j[keep], d[keep]


def d2min(xa, ga, xb, gb, L, rc):
    """Independent vectorized least-squares residuals using directed neighbor pairs."""
    i,j,a = half_pairs(xa,ga,L,rc)
    b = vec(xb,gb,L,i,j)
    idx = np.r_[i,j]
    a = np.r_[a,-a]
    b = np.r_[b,-b]
    count = np.bincount(idx,minlength=len(xa))
    check(count.min()>=3, "undercoordinated D2 neighborhood")

    def product(y,z):
        return np.stack([np.bincount(idx, y[:,k]*z[:,l]) for k in range(2) for l in range(2)],
                        axis=1).reshape(len(xa),2,2)
    F = np.linalg.solve(product(a,a),product(a,b))
    delta = np.einsum("ni,nij->nj",a,F[idx])-b
    return np.bincount(idx, np.sum(delta**2,axis=1))/count


def observables(x, g, L, sigma, model):
    """Separate NumPy energy/force/virial evaluation, in radial power form."""
    i,j,d = half_pairs(x,g,L,2.51)
    a, b = sigma[i], sigma[j]
    eps = np.ones(len(i))
    if model == "PIPL2D":
        diam = (a+b)/2 * (1-.2*abs(a-b))
        cutoff, powers = 1.25, [(1.,12)]
    elif model == "HARM2D":
        diam = (a+b)/2
        cutoff = 1.
    else:
        diam = np.where(a==b, a, .8)
        eps = np.where(a==b, np.where(a==1.,1.,.5), 1.5)
        cutoff, powers = (2.5 if model=="KA2D" else 2**(1/6)), [(4.,12),(-4.,6)]
    q = np.linalg.norm(d, axis=1)/diam
    active = q<cutoff
    i,j,d,q,diam,eps = [a[active] for a in (i,j,d,q,diam,eps)]
    if model=="HARM2D":
        u = .5*(1.-q)**2
        deriv = q-1
    else:
        u = np.zeros(len(q))
        deriv = np.zeros(len(q))
        for c,h in powers:
            u += c*q**(-h)
            deriv -= h*c*q**(-h-1)
            if model!="KAWCA2D":
                # Solve V=V'=V''=0 at q=cutoff for each inverse-power monomial.
                a0 = -(h+2)*(h+4)/8
                a2 = h*(h+4)/4
                a4 = -h*(h+2)/8
                z = q/cutoff
                u += c*cutoff**(-h)*(a0+a2*z*z+a4*z**4)
                deriv += c*cutoff**(-h-1)*(2*a2*z+4*a4*z**3)
        if model=="KAWCA2D":
            u += 1.
    f = (eps*deriv/(diam**2*q))[:,None]*d
    net = np.stack([np.bincount(i,w,minlength=len(x))-np.bincount(j,w,minlength=len(x))
                    for w in f.T], axis=1)
    virial = f.T @ d / L**2
    return ((eps*u).sum()/len(x), -.5*np.trace(virial), virial[0,1],
            np.linalg.norm(net,axis=1).max())


def inspect_one(root, name, row, cid):
    path = root / name / f"c{cid}"
    cfg, y = load_cfg(path.with_suffix(".cfg")), load_lbl(path.with_suffix(".lbl"))
    n = int(row["N"])
    L = cfg["L"]
    model = row["model"]
    dt, limit, threshold, back_th, rc, tol = (float(row[k]) for k in
        ("dgamma","gamma_max","dsig_th","return_th","d2_rcut","ftol"))
    check(n==y["N"]==cfg["N"] and abs(L*L*float(row["rho"])-n)<1.e-9, path, "box")
    x0 = np.c_[cfg["x"],cfg["y"]]
    sigma = cfg["sigma"]
    check(np.isfinite(x0).all() and np.isfinite(sigma).all() and sigma.min()>0, path, "geometry")
    u0,p0,s0,f0 = observables(x0,0,L,sigma,model)
    errs = dict(u0_error=abs(u0-y["u0"]), P0_error=abs(p0-y["P0"]),
                sxy0_error=abs(s0-y["sxy0"]), max_initial_force=f0,
                max_forward_force=0., max_backward_force=0., max_snapshot_force_ratio=0.,
                max_stress_error=0., max_energy_error=0., max_d2_error=0.)
    check(max(errs.values())<2.e-11 and y["fmax0"]<=1.01e-11, path, errs)

    with path.with_suffix(".csv").open() as f:
        steps = [{k:float(v) if v else np.nan for k,v in t.items()} for t in csv.DictReader(f)]
    nstep = round(limit/dt)
    check(len(steps)==2*nstep,path,"run length")
    diag = dict(glass=name,cfg_id=cid,steps=len(steps), candidates=0, accepted=0,
                old_first_any=False, first_any=False, first_old_signs=0, first_events=0,
                first_energy_only=0, first_energy_only_returns=0, first_untagged_nonreturn=0,
                loose_return=0, strict_return=0, strict_stress=0)
    first, accepted, rejected, resolved = [], [], [], []
    # The historical energy cutoff is for counterfactual diagnostics only.
    du_th = 5.e-7 if model=="HARM2D" else 1.e-5
    with path.with_suffix(".evt").open("rb") as snap:
        for a,(sign,suffix) in enumerate([(1,"p"),(-1,"m")]):
            prev_s,prev_u = y["sxy0"],y["u0"]
            nd = 0
            old_full = old_stopped = 0
            stopped = False
            for st,t in enumerate(steps[a*nstep:(a+1)*nstep],1):
                check(t["step"]==st and t["sign"]==sign and abs(t["gamma"]-sign*dt*st)<1.e-13,
                      path, sign, st, "grid")
                ds,du = sign*(t["sxy"]-prev_s), t["u"]-prev_u
                check(abs(ds-t["dsig"])<1.e-13 and abs(du-t["du"])<1.e-13, path, "differences")
                errs["max_forward_force"] = max(errs["max_forward_force"],t["fmax"])
                check(0<=t["fmax"]<=tol and t["it"]>0,path,sign,st,"unconverged")
                candidate = ds < -threshold
                old = candidate or du < -du_th
                # Reproduce the old rule on this very trajectory, with the old
                # stop and also over the entire (matched) observation window.
                old_full += int(old)
                if not stopped:
                    old_stopped += int(old)
                    stopped = old_stopped>=3 and st*dt>=float(row["gamma_fixed"])-1.e-12
                tested = candidate or st==1
                ret = t["max_return"]
                event = candidate and ret>back_th
                check(t["candidate"]==candidate and t["tested"]==tested and
                      t["event"]==event, path,sign,st,"flag mismatch")
                check(np.isfinite(ret)==tested and np.isfinite(t["back_fmax"])==tested,
                      path,sign,st,"reverse test")
                if tested:
                    check(ret>=0 and 0<=t["back_fmax"]<=tol, path,sign,st,"reverse convergence")
                    errs["max_backward_force"] = max(errs["max_backward_force"],t["back_fmax"])
                if st==1:
                    diag["old_first_any"] |= old
                    diag["first_any"] |= event
                    diag["first_old_signs"] += int(old)
                    diag["first_events"] += int(event)
                    diag["first_energy_only"] += int(old and not candidate)
                    diag["first_energy_only_returns"] += int(old and not candidate and ret<=back_th)
                    diag["first_untagged_nonreturn"] += int(not candidate and ret>back_th)
                    first.append(dict(glass=name,cfg_id=cid,sign=sign,sxy0=prev_s,du=du,dsig=ds,
                                      max_return=ret,old=int(old),candidate=int(candidate),event=int(event)))
                if candidate:
                    diag["candidates"] += 1
                    diag["loose_return"] += int(ret>back_th/10)
                    diag["strict_return"] += int(ret>10*back_th)
                    diag["strict_stress"] += int(event and ds < -2*threshold)
                    (accepted if event else rejected).append(ret)
                if event:
                    nd += 1
                    resolved.append(dict(glass=name,cfg_id=cid,sign=sign,step=st,number=nd,
                                         gamma=t["gamma"],dsig=ds,du=du,max_return=ret))
                    if nd==1:
                        check(abs(y["gd1_"+suffix]-dt*st)<1.e-13 and
                              abs(y["ds1_"+suffix]-ds)<1.e-13 and
                              abs(y["du1_"+suffix]-du)<1.e-13, path,"first-event header")
                        check(struct.unpack("<i",snap.read(4))[0]==sign,path,"sign order")
                        pre,post,back = np.frombuffer(snap.read(48*n),"<f8").reshape(3,2,n).transpose(0,2,1)
                        ga,gb = sign*(st-1)*dt, sign*st*dt
                        for state,g,s,u in [(pre,ga,prev_s,prev_u),(post,gb,t["sxy"],t["u"]),
                                            (back,ga,t["back_sxy"],None)]:
                            uu,_,ss,ff = observables(state,g,L,sigma,model)
                            errs["max_stress_error"] = max(errs["max_stress_error"], abs(ss-s))
                            if u is not None:
                                errs["max_energy_error"] = max(errs["max_energy_error"], abs(uu-u))
                            errs["max_snapshot_force_ratio"] = max(errs["max_snapshot_force_ratio"],ff/tol)
                        rev = d2min(pre,ga,back,ga,L,rc)
                        vals = {"cycle1":rev, "drop1":d2min(pre,ga,post,gb,L,rc),
                                "tot1":d2min(x0,0.,post,gb,L,rc)}
                        check(abs(ret-rev.max())<1.e-10, path,"return maximum")
                        # Does the returned field mark the same particles as the forward jump?
                        forward,returned = top5(np.stack([vals["drop1"],rev]))
                        resolved[-1]["first_overlap"] = float((forward & returned).sum()/forward.sum())
                        for key,value in vals.items():
                            delta = np.max(abs(value-y[f"d2_{key}_{suffix}"]))
                            check(delta < 1.e-10, path, key,delta)
                            errs["max_d2_error"] = max(errs["max_d2_error"],delta)
                prev_s,prev_u = t["sxy"],t["u"]
            check(nd==y["nd_"+suffix],path,"count")
            if nd==0:
                check(y["gd1_"+suffix]==-1 and y["ds1_"+suffix]==y["du1_"+suffix]==0,
                      path,"no-event header")
            diag["nd_"+suffix] = nd
            diag["old_full_"+suffix] = old_full
            diag["old_stopped_"+suffix] = old_stopped
            check(nd<=old_full and old_stopped<=old_full,path,"counterfactual count")
            diag["accepted"] += nd
        check(not snap.read(1),path,"trailing snapshots")
    check(errs["max_stress_error"]<1.e-10 and errs["max_energy_error"]<1.e-10 and
          errs["max_snapshot_force_ratio"]<1.002, path,errs)
    diag.update(min_accepted_return=min(accepted,default=np.nan),
                max_rejected_return=max(rejected,default=np.nan))
    for key,v in outcomes(y).items():
        if np.isfinite(v).all():
            top5(v[None,:])
        else:
            check(np.isnan(v).all() and key!=MIXED, path,key)
    check(np.isfinite(outcomes(y)[EVENT]).all()==(min(y["nd_p"],y["nd_m"])>0),path,"eligibility")
    return diag,errs,first,resolved


def summarize(diags):
    d = pd.DataFrame(diags)
    p,m = d.nd_p, d.nd_m
    keep = ["steps","candidates","accepted","old_first_any","first_any","first_old_signs",
            "first_events","first_energy_only","first_energy_only_returns",
            "first_untagged_nonreturn","loose_return","strict_return","strict_stress"]
    return dict(n_cfg=len(d),yield_p=(p>0).sum(),yield_m=(m>0).sum(),
                frac_p=(p>0).mean(),frac_m=(m>0).mean(),both=((p>0)&(m>0)).sum(),
                both3=((p>=3)&(m>=3)).sum(),neither=((p==0)&(m==0)).sum(),
                drops_p=p.sum(),drops_m=m.sum(),mean_p=p.mean(),mean_m=m.mean(),
                **{k:d[k].sum() for k in keep},
                old_full=d.old_full_p.sum()+d.old_full_m.sum(),
                old_stopped=d.old_stopped_p.sum()+d.old_stopped_m.sum(),
                old_yield_p=(d.old_full_p>0).sum(),old_yield_m=(d.old_full_m>0).sum(),
                old_both=((d.old_full_p>0)&(d.old_full_m>0)).sum(),
                min_accepted_return=d.min_accepted_return.min(),
                max_rejected_return=d.max_rejected_return.max())



def inspect_ensemble(data, name, row, limit=None):
    start = int(row["seed_start"])
    ncfg = int(row["n_cfg"])
    if limit:
        ncfg = min(limit,ncfg)
    records = [inspect_one(data,name,row,cid) for cid in range(start,start+ncfg)]
    print("Verified",name,ncfg,flush=True)
    return records


def write_audit(out,history,results):
    summary,first,events,checks,global_checks = [],[],[],[],[]
    for name,row in manifest().items():
        if name not in results:
            continue
        diags = []
        for diag,errs,one,records in results[name]:
            first.extend(one)
            events.extend(records)
            checks.append(dict(glass=name,cfg_id=diag["cfg_id"],**errs))
            diags.append(diag)
        if int(row["N"])==400:
            global_checks.extend(diags)
        summary.append(dict(glass=name,**summarize(diags)))
    summary.append(dict(glass="all_400",**summarize(global_checks)))
    frame = pd.DataFrame(checks)
    audits = dict(historical=history, configurations=len(frame), first_event_snapshots=sum(r["number"]==1 for r in events),
                  maxima=frame.drop(columns=["glass","cfg_id"]).max().to_dict())
    sizes = {name:int(row["N"]) for name,row in manifest().items()}
    overlaps = [r["first_overlap"] for r in events if r["number"]==1 and sizes[r["glass"]]==400]
    if overlaps:
        audits["first_forward_return_overlap_400"] = dict(
            n=len(overlaps), mean=float(np.mean(overlaps)), median=float(np.median(overlaps)),
            below_half=int(np.sum(np.array(overlaps)<.5)))
    print(json.dumps(audits,indent=2))
    (out/"audit.json").write_text(json.dumps(audits,indent=2,allow_nan=False)+"\n")
    for records,stem in [(summary,"event_summary"),(first,"first_steps"),(events,"events"),
                         (checks,"numerical_checks")]:
        pd.DataFrame(records).to_csv(out/(stem+".csv"),index=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data",type=Path,default=Path("data"))
    parser.add_argument("--out",type=Path,default=Path("."))
    parser.add_argument("--limit",type=int,help="debug with a prefix per ensemble")
    parser.add_argument("--n400-only",action="store_true")
    parser.add_argument("--historical-source",type=Path,help="optionally compare to original n400_meta.csv")
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    history,source = historical(Path(__file__).with_name("historical_first.csv"))
    if args.historical_source:
        original,rows = historical(args.historical_source)
        check(history==original and source.equals(rows),"historical projection differs")
    print("Historical audit",history,flush=True)
    results = {}
    for name,row in manifest().items():
        if args.n400_only and int(row["N"])!=400:
            continue
        results[name] = inspect_ensemble(args.data,name,row,args.limit)
    write_audit(args.out,history,results)


if __name__=="__main__":
    main()
