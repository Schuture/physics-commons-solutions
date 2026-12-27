#!/usr/bin/env python3
"""PC-011568. Recompute the revised summary and every fit from individual rows.
Use --posted-only to audit just the old aggregate regressions.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from build_tables import ROOT, jobs, states
from plane_wave import estimates
from regression import evaluate
from resampling import bootstrap


def read(path):
    return pd.read_csv(path, sep="\t", float_precision="round_trip")


def save(data, path):
    path.parent.mkdir(exist_ok=True, parents=True)
    pd.DataFrame(data).to_csv(path, sep="\t", index=False, float_format="%.12g", na_rep="NA")


def sem(x):
    return np.std(x, ddof=1)/np.sqrt(len(x)) if len(x) > 1 else np.nan


def exponent(w, lo, hi):
    """Continuous truncated-power MLE, including exponents below -1.
    Fit the sample mean of log(w/lo) to its expectation. No histogram.
    """
    if len(w) == 0:
        return np.nan
    L = np.log(hi/lo)
    target = np.log(w/lo).mean()/L
    # log(w/lo)/L has density proportional to exp(t u), t=(beta+1)L.
    def moment(t):
        if t < 0:
            return 1 - moment(-t)
        if t < 1.e-4:
            return .5 + t/12 - t**3/720
        return -1/np.expm1(-t) - 1/t
    if not 0 < target < 1:
        return np.nan
    a, b = -2/target, 2/(1-target)
    for _ in range(65):
        m = (a+b)/2
        if moment(m) < target:
            a = m
        else:
            b = m
    return (a+b)/(2*L)-1


def beta_and_se(w, seed, ids, lo, hi):
    if len(w) < 10:
        return np.nan, np.nan
    # Jackknife whole configurations, including those with no modes.
    jk = np.array([exponent(w[seed != s], lo, hi) for s in ids])
    return exponent(w, lo, hi), np.sqrt(len(ids)-1)*np.std(jk)


def audit_posted(out):
    posted = read(ROOT / "audit" / "posted_summary.tsv")
    fits, folds, preds, slopes = [], [], [], []
    evaluate(posted, "posted", fits, folds, preds, slopes, controls=True)
    for name, items in zip(("fits","folds","predictions","slopes"), (fits,folds,preds,slopes)):
        save(items, out / "audit" / ("posted_" + name + ".tsv"))
    return posted


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def load(data):
    cfg = read(data/"configs.tsv")
    columns = {t: read(data/(t + ".tsv")) for t in ("modes","harm","pw","gamma")}
    expected = {key: (s,n) for s,n,key in jobs()}
    require(set(cfg.seed) == set(expected) and cfg.seed.is_unique, "missing/duplicate configuration")
    require(cfg.min_ok.eq(1).all() and cfg.fmax.le(1e-10).all() and cfg.minpivot.gt(0).all(),
            "uncertified minimum")
    require(cfg.MC_err.lt(1e-8).all(), "MC energy disagreement")
    require(((cfg.minEH2.gt(0) & cfg.K.gt(0) & cfg.solve_res.lt(1e-7)) == cfg.EH2_ok.eq(1)).all(),
            "inconsistent stability flag")
    require((cfg.nearly+cfg.nconv+cfg.nfail == cfg.grid**2*cfg.EH2_ok).all(), "missing initializers")
    require((cfg["nunique"] >= cfg.n_phm).all(), "bad output count")
    ok = cfg.query("min_ok == 1 and EH2_ok == 1").copy()
    require(np.allclose(ok.G_xy, ok.G_bh-ok.G_rel, atol=1e-10, rtol=1e-12), "elastic identity")
    require(np.allclose(ok.w0**2,ok.G_xy,rtol=1e-12), "wrong frequency scale")
    for row in cfg.itertuples():
        s, n = expected[row.seed]
        require(row.N == n and row.model == s["model"] and row.Tp == float(s["Tp"])
                and row.rho == float(s["rho"]) and row.omega_max == float(s["omega_max"]),
                f"manifest mismatch at {row.seed}")
        require((row.grid > 0) == (n == 1024), "wrong search size")
    for key, t in columns.items():
        if key == "modes":
            require(set(t.seed).issubset(set(ok[ok.N == 1024].seed)), "bad mode id")
        else:
            require(set(t.seed) == set(ok.seed), "incomplete "+key)
        require(not t.isna().any().any(), "NaN in "+key)
    modes = columns["modes"]
    require(modes.method.eq("phm").all(), "unrecognized mode")
    require(modes.omega.gt(0).all() and modes.gn.le(1.e-5).all(), "mode residual")
    require(not modes.duplicated(["seed","start"]).any(), "duplicate PHM seed")
    counts = modes.groupby("seed").size().reindex(cfg.seed, fill_value=0)
    require(np.array_equal(cfg.n_phm.to_numpy(), counts.to_numpy()), "missing mode rows")
    require((modes.omega <= modes.seed.map(cfg.set_index("seed").omega_max)).all(), "beyond ceiling")
    return cfg, ok, columns


def by_configuration(ok, columns):
    """Include also the N=1024 spectra for a separate size diagnostic."""
    groups = {k: dict(tuple(t.groupby("seed"))) for k,t in columns.items() if k != "modes"}
    masks = {(s["model"],float(s["Tp"])): (float(s["wlo"]),float(s["whi"])) for s in states()}
    rows, waves, stable = [], [], []
    for c in ok.itertuples():
        tag = dict(model=c.model, Tp=c.Tp, N=c.N, seed=c.seed)
        g, h, pw = (groups[k][c.seed] for k in ("gamma","harm","pw"))
        require(len(h)==c.nharm and h.res.lt(1e-7).all() and np.array_equal(h["rank"],np.arange(1,1+c.nharm)) and np.all(np.diff(h.omega)>0), "bad spectrum")
        nw, dw = (80,.04) if c.model=="KALJ" else (100,.02)
        require(len(g)==nw and np.allclose(g.omega,dw*np.arange(1,nw+1), atol=1e-12), "bad gamma grid")
        require(np.allclose(g.eta04,.5*(g.eta04_xy+g.eta04_pu),rtol=1e-12,atol=1e-15), "shear average")
        lo, hi = masks[c.model,c.Tp]
        w = g.omega.to_numpy()
        def window(a,b):
            return (w >= a-1e-10) & (w <= b+1e-10)
        win = window(lo,hi)
        sub = g.eta04.to_numpy()/w**3
        low = win & (w <= .5*(lo+hi)+1e-10)
        means = {k: np.mean(g[k].to_numpy()[win]/w[win]**3) for k in g.columns if k.startswith("eta")}
        rates = dict(nw=int(win.sum()), B3=means.pop("eta04"), B3_lower=sub[low].mean(),
                     B3_upper=sub[win & ~low].mean(),
                     B3_common=sub[window(.12*c.w0,.20*c.w0)].mean(), **means)
        allpw = estimates(c, pw, h)
        if "guard" in allpw:
            stable.append({**tag, **rates, **allpw})
        waves.append({**tag, **{k:v for k,v in allpw.items() if not k.startswith(("main_","fine_","window_"))
                                and k not in ("guard","modes_to_1p4")}})
        rows.append({**tag, **rates, "w0":c.w0, "B3_pw":c.B3_pw_avg, "G_xy":c.G_xy,
                     "G_pure":c.G_pure, "PW24":allpw["kept_24"], "full24":allpw["full_24"]})
    return pd.DataFrame(rows), pd.DataFrame(waves), pd.DataFrame(stable)


def mode_weight(ids, modes, w0, lo=.15, hi=.50, min_eff=3., max_eff=1024., cut=np.inf):
    """One row per accepted seed, even when every count is zero."""
    sub = modes[(modes.N_eff>=min_eff) & (modes.N_eff<=max_eff) & (modes.omega<=cut)]
    a, b = lo*w0, hi*w0
    selected = sub[sub.omega <= b]
    band = selected[selected.omega >= a]
    def totals(frame):
        return frame.groupby("seed").size().reindex(ids,fill_value=0).to_numpy()
    n, m = totals(selected), totals(band)
    scale = 5./(hi**5-lo**5)
    stats = dict(n_cum=int(n.sum()), n_modes=int(m.sum()), n_below=int((n-m).sum()),
                 n_qlm=n.mean()/1024, n_qlm_se=sem(n)/1024, n_band=m.mean()/1024,
                 Ag4_dl=m.mean()*scale/1024, Ag4_dl_se=sem(m)*scale/1024)
    return stats, selected, band, n, m


def fluctuations(c):
    def gamma(x):
        return 1024*np.var(x,ddof=1)/np.mean(x)**2
    def robust(x):
        q = np.quantile(x,[.25,.50,.75])
        return 1024*((q[2]-q[0])/(1.3489795*q[1]))**2
    return dict(gam_G_iso=.5*(gamma(c.G_xy)+gamma(c.G_pure)), gam_G_bh=gamma(c.G_bh),
                gam_G_iqr=.5*(robust(c.G_xy)+robust(c.G_pure)))


def summarize(cfg, ok, raw, bycfg, waves):
    rows, cutoff, tails, per_seed, sensitivity, diagnostics, boot = [], [], [], [], [], [], []
    for s in states():
        model, tp = s["model"], float(s["Tp"])
        tag = dict(model=model, tag=s["tag"], Tp=tp)
        a = ok[(ok.model==model)&(ok.Tp==tp)]
        c, d = a[a.N==1024], a[a.N==4096]
        require(len(c)>1 and len(d)>1, "need at least two accepted samples per size: "+str(tag))
        ids = c.seed.to_numpy()
        obs = bycfg[bycfg.seed.isin(d.seed)]
        mini = bycfg[bycfg.seed.isin(ids)]
        wp = waves[waves.seed.isin(d.seed)]
        w0 = d.w0.mean()
        require((c.omega_max>=.5*w0).all(), "incomplete PHM ceiling")
        modes = raw["modes"][raw["modes"].seed.isin(ids)]
        harmonic = raw["harm"][(raw["harm"].seed.isin(ids))&(raw["harm"]["rank"]<=24)]
        q, sel, band, n, m = mode_weight(ids,modes,w0)
        clip = 2. if model=="KALJ" else np.inf
        old, _, sub, nc, mc = mode_weight(ids,modes,w0,cut=clip)
        beta, se = beta_and_se(band.omega.to_numpy(),band.seed.to_numpy(),ids,.15*w0,.5*w0)
        beta0, se0 = beta_and_se(sub.omega.to_numpy(),sub.seed.to_numpy(),ids,.15*w0,.5*w0)
        beta_lo, _ = beta_and_se(sub.omega.to_numpy(),sub.seed.to_numpy(),ids,.15*w0,min(clip,.5*w0))
        b3, pw = obs.B3.mean(), obs.B3_pw.mean()
        # Historical fourth moment proxy. PHMs are not an orthonormal basis,
        # so this is not an exact additive contribution to the variance.
        g4 = .5*(sel.gamma_xy**4 + sel.gamma_pu**4)
        vol = 1024./float(s["rho"])
        g_qlm = 1024./(vol*d.G_xy.mean())**2 * (g4/sel.omega**4).sum()/len(ids)
        base = dict(**tag, gam_G_qlm=g_qlm, rho=float(s["rho"]), n4=len(d), n1k=len(c), n4_attempt=int(s["n4"]),
                    n1k_attempt=int(s["n1"]), eIS=d.eIS.mean(), P=d.P.mean(), G_xy=d.G_xy.mean(),
                    G_pu=d.G_pure.mean(), vT=d.vT.mean(), vL=d.vL.mean(), w0=w0,
                    wlo=float(s["wlo"]), whi=float(s["whi"]), omega_max=c.omega_max.min(),
                    B3=b3, B3_se=sem(obs.B3), B3_e02=obs.eta02.mean(), B3_e06=obs.eta06.mean(),
                    B3_xy=obs.eta04_xy.mean(), B3_pu=obs.eta04_pu.mean(),
                    B3_pw=pw, B3_pw_se=sem(obs.B3_pw), B3_pw_xy=wp.PW_xy.mean(), ratio=b3/pw,
                    B3_dl=b3*w0**2, B3_pw_dl=pw*w0**2, B3_exc_dl=(b3-pw)*w0**2,
                    Ag4=q["Ag4_dl"]/w0**5, beta_mle=beta, beta_se=se, **q, **fluctuations(c))
        rows.append(base)
        allin = modes[(modes.omega>=.15*w0)&(modes.omega<=.50*w0)]
        below2 = band[band.omega<=2.]
        high = band[band.omega>2.]
        cutoff.append({**tag,"search_max":c.omega_max.min(),"lo":.15*w0,"hi":.5*w0,
                       "n_accepted":len(c),"band_clipped":old["n_modes"],"band":len(band),
                       "new":len(band)-len(sub),"cum_clipped":old["n_cum"],"cum":len(sel),
                       "beta_clipped":beta0,"se_clipped":se0,"beta_correct_support":beta_lo,
                       "beta":beta, "se":se,"n_clipped":old["n_qlm"],"n":q["n_qlm"],
                       "A4_clipped":old["Ag4_dl"],"A4":q["Ag4_dl"]})
        if model=="KALJ":
            require(len(high)==len(band)-len(below2) and len(below2)==len(sub), "tail accounting")
            for r in high.itertuples():
                tails.append(dict(**tag,seed=r.seed,start=r.start,omega=r.omega,w_over_w0=r.omega/w0,
                                  upper=.5*w0,N_eff=r.N_eff,gn=r.gn))
        for i,key in enumerate(ids):
            per_seed.append(dict(**tag,seed=key,band=int(m[i]),cumulative=int(n[i]),
                                 band_clipped=int(mc[i]),cumulative_clipped=int(nc[i])))
        diagnostics.append(dict(**tag, w0=w0, eta02=obs.eta02.mean()/b3,
            eta06=obs.eta06.mean()/b3, m_half=obs.eta04_half.mean()/b3,
            m_quarter=obs.eta04_quarter.mean()/b3, eta02_half=obs.eta02_half.mean()/obs.eta02.mean(),
            upper_lower=obs.B3_upper.mean()/obs.B3_lower.mean(), B3_small=mini.B3.mean(),
            PW_small=mini.B3_pw.mean(), B3_common=obs.B3_common.mean(), full24=obs.full24.mean(),
            PW24=obs.PW24.mean(), PWfirst=wp.PW_first.mean(), PWouter=wp.PW_outer.mean(),
            B3_ratio=b3/pw, B3_xy_over_Dxy=obs.eta04_xy.mean()/wp.PW_xy.mean(),
            median_phm_pr=np.median(band.N_eff)/1024 if len(band) else np.nan,
            median_harm_pr=np.median(harmonic.N_eff)/1024,
            median_bond_pr=np.median(band.e_bpr) if len(band) else np.nan,
            small_artifacts=len(allin)-len(band), high_pr=int((band.N_eff>.2*1024).sum()),
            n_starts=int((c.grid**2).sum()), n_fail=int(c.nfail.sum()),
            n_zero=int((m==0).sum()), cos4=c.cos4.mean(), psi6=c.psi6.mean()))
        require((c.omega_max>=.5*d.w0.max()).all(), "incomplete bootstrap ceiling")
        boot.append((obs,ids,modes[modes.N_eff>=3],c[["G_xy","G_pure"]].to_numpy()))
        # Every alternative uses the same configurations. Vary one setting at a time.
        def add(name, stats=q, y=b3, p=pw, scale=w0):
            sensitivity.append(dict(**tag, sample=name, B3_dl=y*scale**2, B3_pw_dl=p*scale**2,
                                    n_qlm=stats["n_qlm"], Ag4_dl=stats["Ag4_dl"],
                                    n_modes=stats["n_modes"]))
        add("clip2",old)
        for name, change in [("window35",{"hi":.35}),("window40",{"hi":.4}),("window45",{"lo":.20,"hi":.45}),
                             ("include_pairs",{"min_eff":0.}),("PR20",{"max_eff":.20*1024}),
                             ("PR10",{"max_eff":.10*1024})]:
            add(name,mode_weight(ids,modes,w0,**change)[0])
        add("PW24",p=obs.PW24.mean())
        add("both24",p=obs.PW24.mean(),y=obs.full24.mean())
        add("simple",p=wp.PW_xy.mean(),y=obs.eta04_xy.mean())
        add("eta02",y=obs.eta02.mean())
        add("eta06",y=obs.eta06.mean())
        add("common",y=obs.B3_common.mean())
        add("lower",y=obs.B3_lower.mean())
        add("upper",y=obs.B3_upper.mean())
        small0=mini.w0.mean()
        require((c.omega_max>=.5*small0).all(), "small system ceiling")
        add("N1024",mode_weight(ids,modes,small0)[0],y=mini.B3.mean(),p=mini.B3_pw.mean(),scale=small0)
    return tuple(map(pd.DataFrame,(rows,cutoff,tails,per_seed,sensitivity,diagnostics))),boot



def posted_ka_edges(ok, modes, posted, out):
    """Use only the OLD upper and lower limits on the NEW frequencies.
    This comparison holds the scale fixed. No historical observations enter
    the revised fits, nor are low and high counts from different runs added.
    """
    rows, details = [], []
    for ref in posted[posted.model=="KALJ"].itertuples():
        a,b=.15*ref.w0,.5*ref.w0
        ids=ok[(ok.model=="KALJ") & (ok.N==1024) & (ok.Tp==ref.Tp)].seed.to_numpy()
        require(len(ids)>1, "empty KA comparison")
        m=modes[modes.seed.isin(ids)]
        q,_,band,_,_=mode_weight(ids,m,ref.w0)
        clipped,_,low,_,_=mode_weight(ids,m,ref.w0,cut=2.)
        tail=band[band.omega>2.]
        def beta(frame):
            return exponent(frame.omega.to_numpy(),a,b)
        rows.append(dict(Tp=ref.Tp,lo=a,hi=b,posted_band=int(ref.n_modes),posted_beta=ref.beta_mle,
                         new_accepted=len(ids),new_at_2=clipped["n_modes"],new_above_2=len(tail),
                         new_full=q["n_modes"],new_cumulative=q["n_cum"],beta_at_2=beta(low),
                         beta_full=beta(band),n_qlm=q["n_qlm"],Ag4_dl=q["Ag4_dl"]))
        for r in tail.itertuples():
            details.append(dict(Tp=ref.Tp,seed=r.seed,start=r.start,omega=r.omega,hi=b,N_eff=r.N_eff))
    save(rows, out/"audit"/"posted_edges.tsv")
    save(details, out/"audit"/"posted_edge_tail.tsv")


def analyze(data, out, nb=2000):
    t = out/"tables"
    cfg, ok, raw = load(data)
    posted_ka_edges(ok,raw["modes"],read(ROOT/"audit"/"posted_summary.tsv"),out)
    bycfg, waves, stable = by_configuration(ok,raw)
    save(bycfg,t/"damping.tsv")
    save(waves,t/"plane_waves.tsv")
    # Contrasts on identical glasses retain the covariance of the estimators.
    stable["kept_minus_linear"] = stable.main_avg_kept - stable.main_avg_linear
    stable["kept_minus_D"] = stable.main_avg_kept - stable.PW_D
    stable["full_minus_kept"] = stable.main_avg_full - stable.main_avg_kept
    stable["full_minus_broadened"] = stable.main_avg_full - stable.B3
    save(stable,t/"stable.tsv")
    save(stable.select_dtypes("number").drop(columns=["Tp","seed","N"]).agg(["mean","sem"]).T.reset_index()
         .rename(columns={"index":"estimator"}), t/"stable_means.tsv")
    (summary,cut,tail,counts,sensitivity,diag),boot = summarize(cfg,ok,raw,bycfg,waves)
    save(summary,out/"summary_PC011568.tsv")
    for name,frame in [("cutoff",cut),("KALJ_tail",tail),("counts",counts),("variants",sensitivity),
                       ("diagnostics",diag)]:
        save(frame,t/(name+".tsv"))
    fits,folds,preds,slopes = [],[],[],[]
    evaluate(summary,"full",fits,folds,preds,slopes,controls=True)
    for name,sub in sensitivity.groupby("sample",sort=False):
        evaluate(sub,name,fits,folds,preds,slopes)
    evaluate(summary[summary.Tp!=.03],"omit_T030",fits,folds,preds,slopes)
    for name,items in [("fits",fits),("folds",folds),("predictions",preds),("slopes",slopes)]:
        save(items,t/(name+".tsv"))
    save(bootstrap(boot,summary.model.to_numpy(),nb),t/"bootstrap.tsv")
    print(summary[["model","Tp","n4","n1k","B3","B3_pw","n_modes","n_qlm","Ag4_dl","beta_mle"]]
          .to_string(index=False))
    print(pd.DataFrame(fits).query("sample == 'full'").to_string(index=False))
    print("Stable proxy check")
    print(stable[["seed","PW_D","main_avg_linear","main_avg_kept","main_avg_full"]].to_string(index=False))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,default=ROOT)
    p.add_argument("--data",type=Path,default=ROOT/"data")
    p.add_argument("--posted-only",action="store_true")
    p.add_argument("--bootstrap",type=int,default=2000)
    a=p.parse_args()
    audit_posted(a.out)
    if not a.posted_only:
        analyze(a.data,a.out,a.bootstrap)


if __name__ == "__main__":
    main()
