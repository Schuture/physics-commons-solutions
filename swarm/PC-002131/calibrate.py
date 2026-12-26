#!/usr/bin/env python3
"""Reproduce reference fits, reconcile the old control columns, and vary limits.

Run after sim_avalanche.cpp or use the enclosed data/summary.csv and
data/control_hist.csv.gz.  The controls and the original observation grid
determine all calibration numbers, independently of the new local scan.
"""
from pathlib import Path
import itertools
import math
import sys
import numpy as np
import pandas as pd
from scipy import integrate, special, optimize
from analyze import (discrete_pl_mle_untrunc, discrete_pl_ks_untrunc,
                     discrete_pl_mle_trunc)

ROOT = Path(__file__).resolve().parent
# Symmetric half widths around (1.5,2,2), then a strict maximum of BOTH KSs.
# Round the largest control deviation up in steps of .05 and KS up by .02.
OLD = (.15, .20, .30, .03)
CAL = (.15, .30, .45, .10)
LABELS = ['half_tau','half_alpha','half_gamma','KS_lt']


def passed(df, limits=CAL, window=False):
    t, a, g, k = limits
    ts, al, ks, kd = (('tau_w','alp_w','ks_sw','ks_dw') if window else
                      ('tau_3','alp_2','ks_s3','ks_d2'))
    result = df[ts].between(1.5-t,1.5+t) & df[al].between(2-a,2+a)
    if g is not None:
        result &= df.gam_2_30.between(2-g,2+g)
    if k is not None:
        result &= (df[ks] < k) & (df[kd] < k)
    return result


def add_flags(df):
    copy = df.copy()
    copy['strict'] = passed(df, OLD)
    copy['cal'] = passed(df)
    copy['pair'] = passed(df, (.15,.20,None,None))
    copy['win_pair'] = passed(df, (.15,.20,None,None), True)
    return copy


def gamma(d, n, s, lo, hi, min_count=25):
    keep = (d >= lo) & (d <= hi) & (n >= min_count)
    if keep.sum() < 3:
        return np.nan
    return np.polyfit(np.log(d[keep]), np.log(s[keep]/n[keep]), 1)[0]


def controls(data, historic):
    table = pd.read_csv(data/'control_hist.csv.gz')
    fits = []
    for r in historic.itertuples(index=False):
        h = table[table.label == r.label]
        # Above the original size cap there is one record per avalanche.
        s = h[h.kind=='S'].groupby('val').sum(numeric_only=True)
        v, c = s.index.to_numpy(), s['count'].to_numpy()
        d, n, y = h[h.kind=='D'][['val','count','sumS']].to_numpy().T
        assert c.sum() == n.sum() == r.n_av
        assert v@c == y.sum() and int(d.max()) == r.max_D and int(v.max()) == r.max_S
        assert abs((v@c)/r.n_av-r.mean_S) <= 5.1e-6
        assert abs((d@n)/r.n_av-r.mean_D) <= 5.1e-6
        over = c[v>100000].sum()
        def untrunc(x, cnt, lo):
            a, _, num = discrete_pl_mle_untrunc(x,cnt,lo)
            return a, discrete_pl_ks_untrunc(x,cnt,lo,a), num
        old = v <= 100000
        a0,ks0,_ = untrunc(v[old],c[old],3)
        a,ks,ns = untrunc(v,c,3)
        b,kd,nd = untrunc(d,n,2)
        aw,ksw,nsw = discrete_pl_mle_trunc(v,c,3,50)
        bw,kdw,ndw = discrete_pl_mle_trunc(d,n,2,30)
        g0, g = gamma(d,n,y,5,100), gamma(d,n,y,2,30)
        assert np.allclose([a0,ks0,b,kd,g0],
                           [r.tau_3,r.ks_s3,r.alp_2,r.ks_d2,r.gam_2_30],
                           atol=5.1e-5, rtol=0), r.label
        fits.append(dict(label=r.label, group=r.group, seed=r.seed, m=r.m, h=r.h,
                         dt_bins=r.dt_bins, n_av=r.n_av, over=over,
                         tau_3_cap=a0, ks_s3_cap=ks0, gam_5_100=g0,
                         tau_3=a, ks_s3=ks, alp_2=b, ks_d2=kd, gam_2_30=g,
                         n_s3=ns,n_d2=nd,tau_w=aw,ks_sw=ksw,alp_w=bw,ks_dw=kdw,
                         n_sw=nsw,n_dw=ndw))
    out = add_flags(pd.DataFrame(fits))
    # Verify that the declared round-up rule really does give CAL.
    tr = out[out.group=='true_lineage']
    dist = [(tr.tau_3-1.5).abs().max(), (tr.alp_2-2.).abs().max(),
            (tr.gam_2_30-2.).abs().max(), max(tr.ks_s3.max(),tr.ks_d2.max())]
    derived = [math.ceil(d/.05)*.05 for d in dist[:3]] + [(math.floor(dist[3]/.02)+1)*.02]
    np.testing.assert_allclose(CAL,derived)
    print('Max control deviations',dist,'→',CAL)
    out.to_csv(data/'control_fits.csv',index=False,float_format='%.10g')
    return out


def original_rows(df):
    """Keep the denominator from the original reported screen."""
    keep = ((df.op_mode=='exact') & ((df.dt_mult-1).abs()<.15)
            & (df.phase_shift==0) & (df.n_av>=200))
    ex = df[keep].copy()
    assert (ex.dt_bins == np.floor(ex.mean_iei/ex.dt_samp+.5)).all()
    core = ex[~ex.group.isin(['len_conv','seed_err'])].copy()
    assert (len(df),len(ex),len(core),core.label.nunique()) == (214,164,143,143)
    return ex, core


def counts(data, df, historic, ctrl):
    ex,core = original_rows(df)
    null = df[df.group=='white_noise_null']
    out = []
    for name,listing in [('published',historic),('common',ctrl)]:
        sets = dict(lineage=listing[listing.group=='true_lineage'],
                    raw=listing[listing.group=='raw_spike_bin'],
                    core=core,all_obs=ex,white=null)
        for half_t, half_a, half_g, ks in itertools.product(
                [.10,.15,.20,.25], [.2,.30,.35], [.30,.35,.4,.45,None],
                [.03,.05,.06,.08,.09,.10,.15,None]):
            rule = (half_t,half_a,half_g,ks)
            result = dict(basis=name, **dict(zip(LABELS,rule)))
            for key,sub in sets.items():
                yes = passed(sub,rule)
                result[key] = int(yes.sum())
                if key=='core':
                    result['core_labels'] = '|'.join(sub.loc[yes,'label'])
            out.append(result)
    sens = pd.DataFrame(out)
    sens.to_csv(data/'sensitivity.csv',index=False,na_rep='off')
    core_out = add_flags(core)
    core_out[['label','group','m','h','tau_f','noise_frac','z_req','theta','dt_bins',
              'tau_3','ks_s3','alp_2','ks_d2','gam_2_30','tau_w','ks_sw','alp_w','ks_dw',
              'strict','cal','pair','win_pair']].to_csv(data/'core_flags.csv',index=False)
    print('Original core at common limits (label, tau, alpha, KS_S, KS_D, gamma):')
    print(core_out.loc[core_out.cal,['label','tau_3','alp_2','ks_s3','ks_d2','gam_2_30']].to_string(index=False))
    print('Original core totals:',core_out[['strict','cal','pair','win_pair']].sum().to_dict())
    print('Missing gamma on original core:',int(core.gam_2_30.isna().sum()))
    assert int(passed(core,OLD).sum()) == 0
    assert list(historic[passed(historic,OLD)].group) == ['true_lineage','raw_spike_bin']


def score_root(target, lo=2):
    # 5-point derivative of the log normalization. Solve E_model log X = target.
    def lz(a):
        return math.log(special.zeta(a,lo))
    step = .0001
    def root(a):
        return ((lz(a+2*step) - 8*lz(a+step) + 8*lz(a-step) - lz(a-2*step))
                / (12*step) - target)
    return optimize.brentq(root,1.05,4,xtol=1.e-12)


def size_reference(m):
    """Borel-law E[log S] via the PGF. No upper cutoff in the likelihood."""
    p2=m*math.exp(-2*m)
    p3plus=1-math.exp(-m)-p2
    def integrand(u):
        if u==0.:
            return m if m<1 else 2.
        if u==1.:
            return 0.
        # -log(1-u)-m*u, avoiding cancellation near the critical endpoint.
        if u<1.e-4:
            t=u*((1.-m)+u*(.5+u*(1/3+u*(.25+.2*u))))
        else:
            t=-math.log1p(-u)-m*u
        return math.expm1(m*u)*(1.-m+m*u)/t
    value,err = integrate.quad(integrand,0.,1.,points=[1-m] if m<1 else None,
                               epsabs=1.e-12,epsrel=1.e-12,limit=250)
    target=(value-p2*math.log(2.))/p3plus
    tau=score_root(target,lo=3)
    # Bound the remaining CDF discrepancies by the two remaining tails.
    # Exact mass in log space, evaluated in successive blocks for memory.
    ks=cdf=model=logsum=0.
    z=special.zeta(tau,3.)
    start=3
    for stop in range(100000,10000001,100000):
        s=np.arange(start,stop+1,dtype=float)
        mass=np.exp((s-1)*np.log(m*s)-m*s-special.gammaln(s+1))/p3plus
        logsum+=mass@np.log(s)
        empirical=cdf+np.cumsum(mass)
        predicted=model+np.cumsum(s**(-tau)/z)
        ks=max(ks,float(np.max(abs(empirical-predicted))))
        cdf,model=empirical[-1],predicted[-1]
        if max(1-cdf,1-model)<.99*ks:
            break
        start=stop+1
    assert max(1-cdf,1-model)<ks and err<1.e-10
    assert abs((1-model)-special.zeta(tau,stop+1.)/z)<1.e-10
    assert logsum<target+1.e-10
    if m==.95:
        assert abs(logsum-target)<1.e-10
    return dict(tau_3=tau,ks_s3=ks,size_ks_checked_through=stop,
                size_log_fit_target=target,size_log_quad_error=err/p3plus)


def poisson_reference(m, cutoff=2000000):
    """Population fits, D = number of occupied generations including founder.

    p[k] = P(D > k).  E[log D | D>=2] is evaluated by summing by parts.
    Bracket the omitted sum rather than discarding its mass and renormalizing.
    Report truncation effects separately from floating point roundoff.
    """
    K = min(cutoff, math.ceil(45/(1.-m))) if m<1 else cutoff
    p = np.empty(K+1)
    p[0] = 1.
    q = 1.
    for i in range(1,K+1):
        q = -math.expm1(-m*q)
        p[i] = q
    target = math.log(2.) + np.log1p(1./np.arange(2,K+1)) @ p[2:] / p[1]
    err = 2./((K+1)*p[1])
    if m<1:
        err = min(err,m*p[K]/((K+1)*(1-m)*p[1]))
    lo, hi = score_root(target+err), score_root(target)
    # The conditional CDF is monotone in the fitted exponent. Evaluate both
    # endpoints. Beyond L, both survival probabilities are bounded below KS.
    d = np.arange(2,min(K,1000)+1)
    res = []
    for a in [lo,hi]:
        tail = special.zeta(a,d+1.)/special.zeta(a,2.)
        res.append(p[d]/p[1]-tail)
    kmax = np.max(np.abs(res))
    kmin = np.max(np.maximum(0.,np.maximum(res[0],-res[1])))
    assert max(p[d[-1]]/p[1],special.zeta(lo,d[-1]+1.)/special.zeta(lo,2.)) < kmin
    # F_k(w) = E[w^S; D<=k] = w exp(m(F_{k-1}(w)-1)).
    # F'_k(1) gives E[S; D<=k] for the common-window gamma fit.
    fk = 1 - p[:101]
    deriv = np.zeros_like(fk)
    for i in range(1,len(fk)):
        deriv[i] = fk[i]*(1+m*deriv[i-1])
    t = np.arange(1,len(fk))
    prob = -np.diff(p[:101])
    sz = np.diff(deriv)
    gamma2 = gamma(t,prob,sz,2,30,0)
    gamma5 = gamma(t,prob,sz,5,100,0)
    b, kd, _ = discrete_pl_mle_trunc(t,prob*1.e8,2,30)
    s = np.arange(1,51)
    pmf = np.exp((s-1)*np.log(m*s)-m*s-special.gammaln(s+1))
    a, ks, _ = discrete_pl_mle_trunc(s,pmf*1.e8,3,50)
    return dict(m=m,**size_reference(m),K=K,max_log_remainder=err,alp_2=(lo+hi)/2,ks_d2=(kmin+kmax)/2,
                alpha_bracket_width=hi-lo,ks_bracket_width=kmax-kmin,
                gam_2_30=gamma2,gam_5_100=gamma5,tau_w=a,ks_sw=ks,alp_w=b,ks_dw=kd)


def life_period_reference(df, data):
    """First return to 0 from the exact renewal sequence, without simulation.

    The life period is one shorter than the return time. For a given d there
    is no contribution from return times after d+1, even at criticality.
    """
    rows = []
    selected = df[(df.group=='zero_excursion') & (df.offspring=='poisson')]
    for entry in selected.itertuples(index=False):
        for m in [entry.m, 1.]:
            d = np.arange(1,401)
            p = np.ones(401)
            for k in range(400):
                p[k+1] = -np.expm1(-m*p[k])
            u = np.r_[1.,np.exp(-entry.h*np.cumsum(p))]
            first = np.zeros_like(u)
            for n in range(1,len(u)):
                first[n] = u[n]-first[1:n]@u[n-1:0:-1]
            assert abs(first[1]-np.exp(-entry.h))<1e-12 and (first[2:]>0.).all()
            assert np.max(abs(np.convolve(first,u)[1:len(u)]-u[1:]))<1.e-12
            b,ks,_=discrete_pl_mle_trunc(d,first[2:]*1.e10,20,400)
            rows.append(dict(m=m,h=entry.h,kappa_critical=2*entry.h,alpha_20_400=b,
                             ks_20_400=ks,alpha_sim=entry.alp_w if m!=1. else np.nan,
                             n_sim=entry.n_av if m!=1. else np.nan))
    pd.DataFrame(rows).to_csv(data/'renewal_reference.csv',index=False,float_format='%.10g')


def main(data):
    df = pd.read_csv(data/'summary.csv')
    old = df[df.group.isin(['true_lineage','raw_spike_bin'])].copy()
    ctrl = controls(data,old)
    print(ctrl[['label','over','tau_3','alp_2','ks_s3','ks_d2','gam_2_30','gam_5_100',
                'strict','cal','tau_w','alp_w']].round(5).to_string(index=False))
    counts(data,df,old,ctrl)
    life_period_reference(df,data)
    analytic = pd.DataFrame(poisson_reference(m) for m in [.95,.99,.995,.999,.9995,.9998,.9999,1.])
    analytic.to_csv(data/'lineage_reference.csv',index=False,float_format='%.12g')
    print(analytic.round(7).to_string(index=False))


if __name__=='__main__':
    main(Path(sys.argv[1]) if len(sys.argv)>1 else ROOT/'data')
