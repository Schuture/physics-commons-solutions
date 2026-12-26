#!/usr/bin/env python3
"""Cross-check published tables, group splits, and the weighting of ROC-AUC."""
import argparse
from pathlib import Path
import json
import os
for var in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[var] = "1"
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from extract_and_eval import (MIXED, EVENT, MATCHED, FEATURES, MAIN, manifest, auc_components, load_cfg,
                              load_lbl, extract_features_cfg, get_feature_sets, precision)


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def bootstrap_test():
    # Recreate pooled, repeated samples explicitly, including ties and duplicates.
    rng = np.random.default_rng(1219)
    scores = rng.integers(0,8,(7,40))
    y = np.tile(np.arange(40)<2,(7,1))
    M = auc_components(y,scores)
    err = 0.
    for _ in range(100):
        sample = rng.integers(0,7,size=7)
        w = np.bincount(sample,minlength=7)/7
        ref = roc_auc_score(y[sample].ravel(),scores[sample].ravel())
        err = max(err,abs(w @ M @ w-ref))
    require(err < 1.e-12, "bootstrap AUC calculation")
    require(abs(precision(y, np.zeros_like(scores))-.05)<1.e-12, "fractional ties")
    return err


def reconstruct(root, md):
    """Reread the raw data. Rebuild top-k directly without the fitting code's target helpers."""
    scores, labels = {key:[] for key in FEATURES}, {key:[] for key in MAIN}
    keys = {MIXED:"cum3",EVENT:"cycle1"}
    for cid in md.cfg_id:
        base = root/md.glass.iloc[0]/f"c{cid}"
        cfg = load_cfg(base.with_suffix(".cfg"))
        lbl = load_lbl(base.with_suffix(".lbl"))
        frame = extract_features_cfg(cfg)
        cols = [k for k in frame if k.startswith(("vor_", "boo_", "topo_", "cg_", "rad_"))]
        reduced = [k for k in cols if not k.startswith(("rad_", "cg_rad_"))]
        require(len(cols)==72 and len(reduced)==50, "input counts")
        scores["iso_all"].append(frame[cols].to_numpy())
        scores["no_rad"].append(frame[reduced].to_numpy())
        scores["motif_theta"].append(frame["aware_cg_aware_theta"].to_numpy())
        for key, field in keys.items():
            if key==EVENT and (lbl["nd_p"]==0 or lbl["nd_m"]==0):
                labels[key].append(None)
                continue
            vp,vm = (lbl[f"d2_{field}_{s}"] for s in "pm")
            rank = vp/max(np.median(vp),1.e-18)+vm/max(np.median(vm),1.e-18)
            y = np.zeros(len(frame),dtype=bool)
            y[np.argsort(rank)[-int(np.ceil(.05*len(y))):]]=True
            labels[key].append(y)
    return scores, labels


def refit(data, md, ab):
    """Fit from independently selected top-k labels and feature columns.
    For scalar LR the sign follows the class means after clipping and scaling."""
    err, count, lr_err, lr_count = 0., 0, 0., 0
    trained = {}
    for r in ab.itertuples():
        if r.fset not in FEATURES or r.status!="ok":
            continue
        def sample(name,split):
            x,y = data[name]
            keep = md[md.glass==name].split.to_numpy()==split
            ii = [i for i,v in enumerate(y[r.target]) if v is not None and keep[i]]
            z = np.ascontiguousarray(np.concatenate([x[r.fset][i] for i in ii]))
            return z, np.concatenate([y[r.target][i] for i in ii])
        u,v = sample(r.dst,"test")
        if r.fset=="motif_theta":
            x,y = sample(r.src,"train")
            z = np.clip((x-x.mean())/x.std(),-8,8)
            direction = np.sign(z[y].mean()-z[~y].mean())
            score = direction*np.clip((u-x.mean())/x.std(),-8,8)
            err = max(err,abs(roc_auc_score(v,score)-r.auc))
            count+=1
        else:
            key = r.src,r.fset,r.target
            if key not in trained:
                x,y = sample(r.src,"train")
                sc = StandardScaler()
                x = sc.fit_transform(x).clip(-8,8)
                model = LogisticRegression(class_weight="balanced",C=.3,max_iter=1000).fit(x,y)
                trained[key]=sc,model
            sc,model=trained[key]
            score=model.predict_proba(sc.transform(u).clip(-8,8))[:,1]
            lr_err=max(lr_err,abs(roc_auc_score(v,score)-r.auc))
            lr_count+=1
    require(err<1.e-9, f"angle ranking mismatch {err}")
    require(lr_err<1.e-9, f"geometry ranking mismatch {lr_err}")
    return dict(n_angle_AUCs=count,max_angle_AUC_error=err,
                n_geometry_AUCs=lr_count,max_geometry_AUC_error=lr_err)


def main(reconstructed=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--results",type=Path,default=Path("."))
    p.add_argument("--data",type=Path,help="also check diameter independence and refit all primary AUCs")
    p.add_argument("--n400-only",action="store_true")
    p.add_argument("--limit",type=int,help="use same debug prefix as evaluation")
    args = p.parse_args()
    base=args.results
    diag=dict(bootstrap_max_error=bootstrap_test())
    summary=pd.read_csv(base/"event_summary.csv").set_index("glass")
    first=pd.read_csv(base/"first_steps.csv")
    events=pd.read_csv(base/"events.csv")
    scores=pd.read_csv(base/"mean_scores.csv",dtype={"size":str})
    cfg=pd.read_csv(base/"per_config_auc.csv")
    meta, ab, sets = [],[],{}
    sizes = (400,) if args.n400_only else (400,1024)
    for n in sizes:
        pref=base/f"n{n}"
        def table(s):
            return pd.read_csv(str(pref)+"_"+s+".csv")
        m=table("meta")
        a=table("ablation")
        targets=table("targets")
        tr=table("transfer_matrix")
        nr=table("norad_transfer")
        paired=table("matched_targets")
        sets[str(n)] = pd.concat([a,targets[~targets.target.isin(MAIN)],
                                 tr[(tr.model!="logreg")|(tr.scaling!="r1")]],ignore_index=True)
        for t in [a,targets,tr,nr,table("orientation"),table("train_conv")]:
            ok=t.status=="ok"
            require((ok==((t.n_train_cfg>=2)&(t.n_test_cfg>=2))).all(),"invalid eligibility")
            require(t[ok].auc.between(0.,1.).all() and not t[~ok].auc.notna().any(),"invalid AUC")
        cols = ["target","src","dst","fset","auc","auc_cfg","n_train_cfg","n_test_cfg"]
        def same_part(u,v):
            sort = ["target","src","dst","fset"]
            pd.testing.assert_frame_equal(u[cols].sort_values(sort).reset_index(drop=True),
                                          v[cols].sort_values(sort).reset_index(drop=True))
        same_part(a[a.fset=="no_rad"],nr)
        same_part(a[a.fset.isin(FEATURES)],targets[targets.target.isin(MAIN)])
        same_part(a[a.fset=="iso_all"],tr[(tr.model=="logreg")&(tr.scaling=="r1")])
        # A target comparison must use the same set of ordered pairs and groups.
        by=["fset","src","dst","n_train_cfg","n_test_cfg","status"]
        ref=targets[targets.target==EVENT].set_index(by).sort_index()
        for label in (MATCHED,"y_drop1_iso"):
            alt=targets[targets.target==label].set_index(by).sort_index()
            require(alt.index.equals(ref.index),"unmatched groups")
            change=alt.auc-ref.auc
            for r in paired[paired.target==label].itertuples():
                z=change[(ref.index.get_level_values("fset")==r.fset)&
                         (ref.same==(r.comparison=="within"))].dropna()
                require(r.reference==EVENT and len(z)==r.n_pairs and abs(z.mean()-r.difference)<1.e-12,
                        "paired difference")
        for name,row in manifest().items():
            if int(row["N"])!=n:
                continue
            count = int(row["n_cfg"])
            if args.limit:
                count=min(args.limit,count)
            g=m[m.glass==name]
            expect=np.arange(count)+int(row["seed_start"])
            require(np.array_equal(g.cfg_id,expect),name+" IDs")
            order=np.random.default_rng(101).permutation(expect)
            require(np.array_equal(sorted(g[g.split=="train"].cfg_id),sorted(order[:int(.7*count)])),
                    name+" split")
            require(set(g.split)=={"train","test"},name+" split labels")
            r=summary.loc[name]
            require(count==r.n_cfg and r.both==((g.nd_p>0)&(g.nd_m>0)).sum(),name+" both")
            require(r.accepted==g.nd_p.sum()+g.nd_m.sum(),name+" counts")
            s=first[first.glass==name]
            require(len(s)==2*count and s.groupby("cfg_id").event.max().sum()==r.first_any,name+" first")
            e=events[events.glass==name]
            require(len(e)==r.accepted,name+" event rows")
            for sign,k in ((1,"p"),(-1,"m")):
                cnt=e[e.sign==sign].groupby("cfg_id").size().reindex(expect,fill_value=0)
                require(np.array_equal(g["nd_"+k],cnt),name+" directional drops")
                require(r["yield_"+k]==(cnt>0).sum(),name+" yield")
            if args.data:
                c=load_cfg(args.data/name/f"c{expect[0]}.cfg")
                df=extract_features_cfg(c)
                inputs={k:c[k] for k in ("N","L","x","y")}
                no_sizes=extract_features_cfg(inputs,include_rad_aware=False)
                for key in ("iso_all","no_rad"):
                    cc=get_feature_sets(df)[key]
                    require(np.array_equal(df[cc].values,no_sizes[cc].values),
                            name+" diameter leakage "+key)
        meta.append(m)
        ab.append(a)
    if 1024 in sizes:
        sets["400_to_1024"]=pd.read_csv(base/"xsize_400_to_1024.csv")
        ab.append(sets["400_to_1024"])
    m = pd.concat(meta,ignore_index=True)
    a = pd.concat(ab,ignore_index=True)
    require(m.seed.is_unique, "duplicate simulation seeds")
    require((m.N.sum()==152912) if not args.limit and 1024 in sizes else True,"particle count")
    for r in scores.itertuples():
        tab=sets[r.size]
        mask=(tab.target==r.target)&(tab.model==r.model)&(tab.scaling==r.scaling)&(tab.fset==r.fset)
        sub=tab[mask & (tab.status=="ok")]
        if r.comparison!="cross_size":
            sub=sub[sub.same==(r.comparison=="within")]
        require(len(sub)==r.n_pairs and (sub.auc>.5).sum()==r.above_half,"pair count")
        for k in ("auc","auc_cfg","p5","rho"):
            require(np.isclose(sub[k].mean(),getattr(r,k),atol=1.e-12,rtol=0,equal_nan=True),
                    "macro mean "+k)
    group=cfg.groupby(["target","fset","src","dst"])
    require(not cfg.duplicated(["target","fset","src","dst","cfg_id"]).any(),"duplicate scores")
    n_primary=0
    for r in a[a.fset.isin(FEATURES)].itertuples():
        def ids(name,split):
            s=m[(m.glass==name)&(m.split==split)]
            if r.target==EVENT:
                s=s[(s.nd_p>0)&(s.nd_m>0)]
            return set(s.cfg_id)
        tr=ids(r.src,"train")
        te=ids(r.dst,"test")
        require(r.n_train_cfg==len(tr) and r.n_test_cfg==len(te),"wrong train/test count")
        require(r.src!=r.dst or not (tr&te),"overlap")
        if r.status=="ok":
            part=group.get_group((r.target,r.fset,r.src,r.dst))
            require(set(part.cfg_id)==te and abs(part.auc.mean()-r.auc_cfg)<1.e-12,"per-config AUC")
            n_primary+=1
    require(n_primary==len(group),"unaccounted configuration rows")
    diag.update(configurations=len(m),particles=int(m.N.sum()),macro_rows=len(scores),
                primary_pair_rows=n_primary,per_config_rows=len(cfg))
    if args.data:
        raw = {} if reconstructed is None else reconstructed
        for name,g in m.groupby("glass",sort=False):
            if name not in raw:
                raw[name]=reconstruct(args.data,g)
        diag.update(refit(raw,m,a))
        diag["geometry_without_diameters"]=list(m.glass.unique())
    print(json.dumps(diag,indent=2))
    (base/"validation.json").write_text(json.dumps(diag,indent=2)+"\n")


if __name__=="__main__":
    main()
