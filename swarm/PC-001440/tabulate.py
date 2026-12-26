"""Build the published tables from the stored relaxation data (NumPy + SciPy only)."""
from __future__ import annotations

import csv
import json
from functools import lru_cache
from math import comb
import numpy as np

from prepare_cells import BULK, FACETS, DATA, LARGE, STUDY_GBS, POTS, cellfile, INPUTS
from validate_stgb import EV_A2_TO_JM2 as C
from search import keyname, POOLS, coverage
from refine_splits_and_large import parse_key, pool_info, REFINED, valid
from relaxation import distances
from run_plan import records, other_partitions


def csv_load(name):
    with (DATA/name).open(newline='') as f:
        return list(csv.DictReader(f))


def save_csv(name, rows):
    with (DATA/name).open('w', newline='') as f:
        wr = csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        wr.writeheader()
        wr.writerows(rows)


def save_json(name,obj):
    def native(x):
        return x.item() if isinstance(x,np.generic) else x.tolist()
    (DATA/name).write_text(json.dumps(obj,indent=2,allow_nan=False,default=native)+'\n')


@lru_cache(None)
def cell(label,pot):
    with np.load(cellfile(label,pot)) as z:
        return {k: z[k] if z[k].ndim else float(z[k]) for k in z}


def row_dist(x,fe,b,branch,zc):
    ds = distances(x,len(fe),b)
    h = x[len(fe):]
    # Measure H relative to the original cut (intact) or the new Fe face.
    # A positive height on a face points into the vacuum.
    if branch=='G':
        heights = h[:,2]-zc
    else:
        sign = -1 if branch=='U' else 1
        heights = sign*h[:,2] - max(sign*x[:len(fe),2])
    # Additional positional diagnostic only. Count H past the midplane
    # toward an outer face, using the original cut and current Fe bounds.
    zlo,zhi=x[:len(fe),2].min(),x[:len(fe),2].max()
    if branch=='G':
        remote=(h[:,2]<(zlo+zc)*.5)|(h[:,2]>(zhi+zc)*.5)
    elif branch=='U':
        remote=h[:,2]>(zlo+zhi)*.5
    else:
        remote=h[:,2]<(zlo+zhi)*.5
    ds.update(h_zmin_A=heights.min(),h_zmax_A=heights.max(),toward_remote=int(remote.sum()))
    return ds


class Endpoint:
    def __init__(self,key, ledger):
        label,pot,branch,n = parse_key(key)
        self.key = key
        c = cell(label,pot)
        fe, box, zc = c[branch],c['box'],c['z']
        self.e0 = c['e'+branch]
        path = POOLS/(key+'.npz')
        i,x,en,ok = pool_info(path,len(fe),box)
        self.energies, self.ok = en,ok
        self.raw = en[ok]
        self.m = len(en)
        assert self.ok.sum() >= 2
        base = dict(key=key,label=label,pot=pot,branch=branch,n_h=n,n_fe=len(fe))
        with np.load(path) as a:
            final,forces,evals=a['final'],a['fmax'],a['evals']
            retries=dict(zip(a['retry_index'],a['before_fmax'])) if 'retry_index' in a else {}
            assert final.shape==(len(en),len(fe)+n,3),key
            for j, e in enumerate(en):
                d = row_dist(final[j],fe,box,branch,zc)
                ledger.append(dict(**base,source='random',index=j,accepted=int(ok[j]),selected=0,
                    fmax_before_retry_eVA=retries.get(j),
                    E_eV=e,relative_eV=e-self.e0,max_component_eVA=forces[j],
                    evaluations=evals[j],**d))
        with np.load(REFINED/(key+'.npz')) as a:
            assert a['index'][0]==i and np.array_equal(x,a['start'][0]), key
            j = int(a['pick'])
            assert j==np.argmin(np.where(a['valid'],a['energy'],np.inf))
            self.e, self.tight = float(a['energy'][j]),float(a['energy'][0])
            self.source = str(a['source'][j])
            self.index = int(a['index'][j])
            self.fmax = float(a['fmax'][j])
            for r, e in enumerate(a['energy']):
                y = a['final'][r]
                d = row_dist(y,fe,box,branch,zc)
                assert valid(y,len(fe),box,a['fmax'][r],1e-4)==a['valid'][r]
                if j==r:
                    self.d = d
                ledger.append(dict(**base,source=a['source'][r],index=a['index'][r],
                    accepted=int(a['valid'][r]),selected=int(r==j),fmax_before_retry_eVA=None,E_eV=e,relative_eV=e-self.e0,
                    max_component_eVA=a['fmax'][r],evaluations=a['evals'][r],**d))
        assert self.e <= en[i]+1e-7 and np.isfinite(self.e),key

    def best(self,start=0,end=None):
        a = self.energies[start:end][self.ok[start:end]]
        return float(min(a)) if len(a) else None

    def stats(self):
        return dict(key=self.key,attempted=self.m,accepted=len(self.raw),E0_eV=self.e0,
                    min_eV=self.raw.min(),max_eV=self.raw.max(),sd_eV=self.raw.std(),
                    range_eV=np.ptp(self.raw),best_tight_eV=self.tight,
                    selected_eV=self.e,selected_source=self.source,
                    selected_index=self.index,max_component_eVA=self.fmax,**self.d)


def facets(ep):
    rows,summary = [],[]
    for facet in FACETS:
        label='F'+facet
        bypot={}
        for pot in POTS:
            p=ep[keyname(label,pot,'F',1)]
            c=cell(label,pot)
            b=BULK[pot]
            area=c['box'][0]*c['box'][1]
            e_ins=p.e-p.e0
            g=(p.e0-len(c['F'])*b['E_coh_eV'])*C/(2*area)
            r=dict(pot=pot,surface=f'({facet})',n_atoms=len(c['F']),area_A2=area,
                   Lz_slab_A=c['box'][2]-16.,gamma_FS_Jm2=g,E_ins_FS_eV=e_ins,
                   E_ads_halfH2_eV=e_ins-0.5*b['E_H2_rel_eV'],E_trap_FS_eV=b['E_ins_T_eV']-e_ins,
                   n_starts=p.m,n_valid=len(p.raw),n_hit_1meV=int(sum(p.raw<=p.e+.001)),
                   E_span_eV=np.ptp(p.raw),sd_eV=p.raw.std(),source=p.source,index=p.index,
                   first_half_eV=b['E_ins_T_eV']-(p.best(0,p.m//2)-p.e0),
                   second_half_eV=b['E_ins_T_eV']-(p.best(p.m//2)-p.e0))
            with np.load(REFINED/(p.key+'.npz')) as a:
                xyz=a['final'][int(a['pick'])]
                r.update(x_H_A=xyz[-1,0],y_H_A=xyz[-1,1],height_H_A=xyz[-1,2]-xyz[:-1,2].max())
            rows.append(r)
            bypot[pot]=r
        shift = lambda field: 1.e3*(bypot['nqc'][field]-bypot['pace'][field])
        r=dict(facet=facet,shift_meV=shift('E_trap_FS_eV'),
               first_half_meV=shift('first_half_eV'),second_half_meV=shift('second_half_eV'))
        for pot,v in bypot.items():
            r.update({pot+'_trap_eV':v['E_trap_FS_eV'],pot+'_gamma_Jm2':v['gamma_FS_Jm2'],
                      pot+'_hits':v['n_hit_1meV'],pot+'_starts':v['n_starts']})
        for pot in ('wen','kumar'):
            r[pot+'_vs_pace_pct']=100*(r[pot+'_gamma_Jm2']/r['pace_gamma_Jm2']-1)
        summary.append(r)
    save_json('surfaces_cache.json',rows)
    save_csv('surface_search.csv',rows)
    save_csv('facet_shifts.csv',sorted(summary,key=lambda r:-r['shift_meV']))
    return rows, summary


def endpoint_clean(label,pot):
    c=cell(label,pot)
    s=STUDY_GBS[int(label[1:])]
    area=np.prod(c['box'][:2])
    w0=C*(c['eL']+c['eU']-c['eG'])/area
    return dict(label=label,gb=s['name'],kind=s['kind'],angle_deg=s['angle_deg'],pot=pot,
                n_fe=len(c['G']),n_fe_lower=len(c['L']),n_fe_upper=len(c['U']),area_A2=area,
                W_sep_relax_Jm2=w0,E_G0_eV=c['eG'],E_L0_eV=c['eL'],E_U0_eV=c['eU'])


def subset_minimum(energies):
    """Exact moments of the minimum of a uniformly chosen half-size subset.

    Compute centered moments first. Equal-energy ranks are harmless because
    they contribute the same value to the weighted sum.
    """
    x=np.sort(np.asarray(energies))
    m=len(x)
    k=max(1,m//2)
    weights=np.array([comb(m-i-1,k-1)/comb(m,k) for i in range(m)])
    assert abs(sum(weights)-1.)<1.e-12
    dx=x-x[0]
    mean=weights@dx
    return k, x[0]+mean, weights@((dx-mean)**2)


def work(ep,label,pot,n,lo):
    g,l,u=ps=[ep[keyname(label,pot,t,m)] for t,m in [('G',n),('L',lo),('U',n-lo)]]
    clean=endpoint_clean(label,pot)
    area=clean['area_A2']
    scale=C/area
    w0=clean['W_sep_relax_Jm2']
    dG=g.e-g.e0
    dS=l.e+u.e-l.e0-u.e0
    w=scale*(l.e+u.e-g.e)
    delta=w-w0
    assert abs(delta-scale*(dS-dG))<1.e-9
    # Under the product of empirical start distributions in the three cells,
    # SD(W) = C/A times sqrt(sum of the three population variances).
    dist=scale*(l.raw[:,None,None]+u.raw[None,:,None]-g.raw[None,None,:])
    q=np.quantile(dist,[0,.10,.50,.90,1])
    assert abs(dist.std()-scale*np.sqrt(sum(p.raw.var() for p in ps)))<1.e-10
    def wk(energies):
        eg,el,eu=energies
        return None if None in energies else scale*(el+eu-eg)
    def low(k):
        return wk([p.best(0,k) for p in ps])
    moments=[subset_minimum(p.raw) for p in ps]
    mean_best=wk([v[1] for v in moments])
    sd_best=scale*np.sqrt(sum(v[2] for v in moments))
    wraw=low(None)
    wown=wk([p.tight for p in ps])
    wfirst=wk([p.best(0,p.m//2) for p in ps])
    wlast=wk([p.best(p.m//2) for p in ps])
    tet=BULK[pot]['E_ins_T_eV']
    hh=[p.d['h_h'] for p in (l,u) if p.d['h_h'] is not None]
    r=dict(label=label,gb=clean['gb'],kind=clean['kind'],pot=pot,n_fe=clean['n_fe'],
           n_h=n,area_A2=area,gamma_H_A2=n/area,n_h_lower=lo,n_h_upper=n-lo,
           W_sep_0_Jm2=w0,W_sep_relax_Jm2=w,dW_sep_Jm2=delta,
           W_sd_Jm2=dist.std(),W_min_Jm2=q[0],W_p10_Jm2=q[1],W_median_Jm2=q[2],W_p90_Jm2=q[3],W_max_Jm2=q[4],
           W_half1_Jm2=wfirst,W_half2_Jm2=wlast,W_half_gap_Jm2=abs(wfirst-wlast),
           W_subset_mean_Jm2=mean_best,W_subset_sd_Jm2=sd_best,
           W_random_Jm2=wraw,W_tight_Jm2=wown,W_refine_change_Jm2=wown-wraw,
           W_extra_change_Jm2=w-wown,
           E_G_eV=g.e,E_L_eV=l.e,E_U_eV=u.e,
           E_G0_eV=g.e0,E_L0_eV=l.e0,E_U0_eV=u.e0,
           pe_eq_minus_clean_eV=dG,pe_split_minus_clean_eV=l.e+u.e-g.e0,
           surface_increment_eV=dS,E_trap_GB_avg_eV=tet-dG/n,
           E_trap_FS_avg_eV=tet-dS/n,potency_eV_per_H=(dS-dG)/n,
           min_d_FeFe_A=g.d['fe_fe'],min_d_FeH_A=g.d['fe_h'],min_d_HH_A=g.d['h_h'],
           cleaved_min_d_FeFe_A=min(p.d['fe_fe'] for p in (l,u)),
           cleaved_min_d_FeH_A=min(p.d['fe_h'] for p in (l,u)),
           cleaved_min_d_HH_A=min(hh) if hh else None,
           max_component_eVA=max(p.fmax for p in ps))
    for role,p in zip('GLU',ps):
        r.update({role+'_key':p.key,role+'_starts':p.m,role+'_accepted':len(p.raw),
                  role+'_source':p.source,role+'_index':p.index,
                  role+'_subset_size':len(p.raw)//2,
                  role+'_within_1meV':int(sum(p.raw<=p.e+.001)),
                  role+'_raw_span_eV':np.ptp(p.raw),role+'_raw_sd_eV':p.raw.std(),
                  role+'_tight_drop_eV':p.raw.min()-p.tight,
                  role+'_extra_drop_eV':p.tight-p.e})
    trace=[]
    for k in sorted({1,2,4,8,16,24,32,48,64,min(p.m for p in ps)}):
        if k>min(p.m for p in ps):
            continue
        eg,el,eu=[p.best(0,k) for p in ps]
        trace.append(dict(label=label,pot=pot,n_h=n,n_h_lower=lo,n_h_upper=n-lo,
                          starts=k,E_G_eV=eg,E_L_eV=el,E_U_eV=eu,W_Jm2=low(k)))
    return r,trace


def changes(row,old):
    """Compare to the two original energies measured from the same clean GB."""
    r=row
    scale=C/r['area_A2']
    go=float(old['pe_eq_minus_clean_eV'])
    so=float(old['pe_split_minus_clean_eV'])
    dg=go-r['pe_eq_minus_clean_eV']
    ds=so-r['pe_split_minus_clean_eV']
    wold=scale*(so-go)
    assert abs(wold-float(old['W_sep_relax_Jm2']))<2.e-4, (old,wold)
    wswap=scale*(r['pe_split_minus_clean_eV']-go)
    assert abs(wold-scale*ds+scale*dg-r['W_sep_relax_Jm2'])<1.e-9
    return dict(label=r['label'],gb=r['gb'],pot=r['pot'],n_h=r['n_h'],
                old_L=int(old['n_h_lower']),old_U=int(old['n_h_upper']),
                L=r['n_h_lower'],U=r['n_h_upper'],old_W_Jm2=float(old['W_sep_relax_Jm2']),
                old_W_from_energies_Jm2=wold,lower_S_eV=ds,lower_G_eV=dg,
                change_S_Jm2=-scale*ds,change_G_Jm2=scale*dg,
                W_with_old_G_Jm2=wswap,updated_W_Jm2=r['W_sep_relax_Jm2'],
                delta_from_posted_Jm2=r['W_sep_relax_Jm2']-float(old['W_sep_relax_Jm2']))



def partition_test(ep,r,k,reason,old):
    # Keep the same selected intact energy across all allocations of n H.
    # The two old 0+3 rows use the clean lower half with zero variance.
    label,pot,n=r['label'],r['pot'],r['n_h']
    scale=C/r['area_A2']
    keys=[keyname(label,pot,b,j) for b,j in [('G',n),('L',k),('U',n-k)]]
    ps=[ep.get(key) for key in keys]
    g,l,u=ps
    assert g and u and ((k==0 and l is None) or (k>0 and l))
    eL=l.e if l else r['E_L0_eV']
    w=scale*(eL+u.e-g.e)
    dist=scale*((l.raw if l else np.array([eL]))[:,None,None]+u.raw[None,:,None]-g.raw[None,None,:])
    def half(which):
        return scale*sum(sign*(x.best(0,x.m//2) if which==1 else x.best(x.m//2)) if x else eL
                         for sign,x in zip([-1,1,1],ps))
    ans=dict(label=label,gb=r['gb'],pot=pot,n_h=n,area_A2=r['area_A2'],gamma_H_A2=r['gamma_H_A2'],
             n_h_lower=k,n_h_upper=n-k,reason=reason,
             posted_split=int(k==int(old['n_h_lower'])),W_sep_relax_Jm2=w,
             dW_sep_Jm2=w-r['W_sep_0_Jm2'],change_from_primary_Jm2=w-r['W_sep_relax_Jm2'],
             W_sd_Jm2=dist.std(),W_min_Jm2=dist.min(),W_max_Jm2=dist.max(),
             W_half1_Jm2=half(1),W_half2_Jm2=half(2),
             E_G_eV=g.e,E_L_eV=eL,E_U_eV=u.e)
    for b,p,key in zip('GLU',ps,keys):
        ans.update({b+'_key':key,b+'_starts':p.m if p else 0,
                    b+'_accepted':len(p.raw) if p else 0})
    return ans


def paired(rows):
    ans=[]
    for p in rows:
        if p['pot']!='pace':
            continue
        q=next(r for r in rows if r['label']==p['label'] and r['pot']=='nqc' and r['n_h']==p['n_h'])
        assert q['area_A2']==p['area_A2'] and q['n_h_lower']==p['n_h_lower']
        dg=q['E_trap_GB_avg_eV']-p['E_trap_GB_avg_eV']
        ds=q['E_trap_FS_avg_eV']-p['E_trap_FS_avg_eV']
        observed=q['W_sep_relax_Jm2']-p['W_sep_relax_Jm2']
        predicted=C*p['gamma_H_A2']*(dg-ds)
        assert abs(observed-predicted)<1e-9
        ans.append(dict(label=p['label'],gb=p['gb'],n_h=p['n_h'],gamma_H_A2=p['gamma_H_A2'],
                        n_h_lower=p['n_h_lower'],n_h_upper=p['n_h_upper'],
                        dT_G_meV=1000*dg,dT_S_meV=1000*ds,N_minus_P_Jm2=observed,
                        identity_Jm2=predicted,residual_Jm2=observed-predicted,
                        N_minus_P_first_half_Jm2=q['W_half1_Jm2']-p['W_half1_Jm2'],
                        N_minus_P_second_half_Jm2=q['W_half2_Jm2']-p['W_half2_Jm2']))
    return ans


def review_anchors(small,ep,posted):
    review=[]
    for label,n in [('G0',15),('G2',11),('G5',20)]:
        r=next(a for a in small if a['label']==label and a['n_h']==n and a['pot']=='pace')
        old=posted[r['gb'],'pace',n]
        scale=C/r['area_A2']
        for k in [16,32,'selected']:
            g,l,u=[ep[r[b+'_key']] for b in 'GLU']
            if k=='selected':
                eg,el,eu=g.e,l.e,u.e
            elif min(g.m,l.m,u.m)>=k:
                eg,el,eu=[p.best(0,k) for p in (g,l,u)]
            else:
                continue
            gain_s=float(old['pe_split_minus_clean_eV'])-(el+eu-g.e0)
            gain_g=float(old['pe_eq_minus_clean_eV'])-(eg-g.e0)
            review.append(dict(gb=r['gb'],n_h=n,L=n//2,U=n-n//2,stage=k,
                      W_posted_Jm2=float(old['W_sep_relax_Jm2']),lower_S_eV=gain_s,lower_G_eV=gain_g,
                      W_with_old_G_Jm2=scale*(el+eu-g.e0-float(old['pe_eq_minus_clean_eV'])),
                      W_with_new_G_Jm2=scale*(el+eu-eg),W_sd_Jm2=r['W_sd_Jm2'] if k=='selected' else None,
                      W_subset_sd_Jm2=r['W_subset_sd_Jm2'] if k=='selected' else None,
                      W_half1_Jm2=r['W_half1_Jm2'] if k=='selected' else None,
                      W_half2_Jm2=r['W_half2_Jm2'] if k=='selected' else None,
                      W_tight_Jm2=r['W_tight_Jm2'] if k=='selected' else None,
                      selected_G_source=r['G_source'] if k=='selected' else None))
    return review


def summaries(ep):
    rows=[]
    series=[]
    geometry=[]
    clean=[]
    for prefix,ix in [('G',range(7)),('B',LARGE)]:
        for i in ix:
            label=f'{prefix}{i}'
            s=STUDY_GBS[i]
            for pot in (POTS if prefix=='G' else POTS[:2]):
                b=cell(label,pot)
                cl=endpoint_clean(label,pot)
                clean.append(cl)
                geometry.append(dict(label=label,gb=s['name'],pot=pot,upper=s['surf_top'],
                                     lower=s['surf_bot'],box_A=b['box'],z_cut_A=b['z'],
                                     n_fe=cl['n_fe'],n_fe_lower=cl['n_fe_lower'],n_fe_upper=cl['n_fe_upper'],
                                     repeats=s['small' if prefix=='G' else 'large'],
                                     counts=coverage(label),file='cells/'+cellfile(label,pot).name))
                for n in coverage(label):
                    r,tr=work(ep,label,pot,n,n//2)
                    rows.append(r)
                    series.extend(tr)
    small=[r for r in rows if r['label'][0]=='G']
    big=[r for r in rows if r['label'][0]=='B']
    assert len(small)==108 and len(big)==4
    posted={(r['gb'],r['pot'],int(r['n_h'])):r for r in csv_load('posted_energies.csv')}
    comp,tests=[],[]
    for r in small:
        old=posted[r['gb'],r['pot'],r['n_h']]
        a=changes(r,old)
        splits=[(r['n_h_lower'],'primary')]+other_partitions(r['label'],r['pot'],r['n_h'])
        group=[partition_test(ep,r,k,reason,old) for k,reason in splits]
        assert abs(group[0]['change_from_primary_Jm2'])<1e-10
        assert abs(group[0]['W_sd_Jm2']-r['W_sd_Jm2'])<1e-10
        same,=[v for v in group if v['posted_split']]
        a.update(lower_S_at_posted_split_eV=float(old['pe_split_minus_clean_eV'])-
                 (same['E_L_eV']+same['E_U_eV']-r['E_G0_eV']),
                 W_at_posted_split_Jm2=same['W_sep_relax_Jm2'],
                 W_with_posted_products_new_G_Jm2=(float(old['pe_split_minus_clean_eV'])-
                       r['pe_eq_minus_clean_eV'])*C/r['area_A2'],
                 primary_minus_posted_split_Jm2=-same['change_from_primary_Jm2'])
        comp.append(a)
        tests.extend(group)
    save_csv('split_sensitivity.csv',tests)
    review=review_anchors(small,ep,posted)
    for old in csv_load('posted_gb_clean_summary.csv'):
        q=next(r for r in clean if r['label'].startswith('G') and r['pot']==old['pot'] and r['gb']==old['gb'])
        assert q['n_fe']==int(old['n_fe'])
        q['posted_W0_Jm2']=float(old['W_sep_relax_Jm2'])
        q['clean_difference_Jm2']=q['W_sep_relax_Jm2']-q['posted_W0_Jm2']
    for r in big:
        old=next(x for x in csv_load('posted_gb_large_cells.csv')
                 if (r['gb'],r['pot'])==(x['gb'],x['pot']))
        assert r['n_fe']==int(old['n_fe']) and r['n_h']==int(old['nh_large'])
        r['posted_W_Jm2']=float(old['W_sep_H_large_Jm2'])
        r['delta_from_posted_Jm2']=r['W_sep_relax_Jm2']-r['posted_W_Jm2']
    save_csv('gb_h_decohesion.csv',small)
    save_csv('gb_h_large.csv',big)
    save_csv('start_dependence.csv',series)
    save_csv('change_from_posted.csv',comp)
    save_csv('review_check.csv',review)
    save_csv('gb_clean_summary.csv',[r for r in clean if r['label'][0]=='G'])
    save_json('bicrystal_manifest.json',geometry)
    pairs=paired(rows)
    save_csv('decomposition.csv',pairs)
    large=[]
    for old in csv_load('posted_gb_large_cells.csv'):
        a=next((x for x in big if (x['gb'],x['pot'])==(old['gb'],old['pot'])),None)
        base=next(x for x in clean if x['label'][0]=='G' and (x['gb'],x['pot'])==(old['gb'],old['pot']))
        w0=a['W_sep_0_Jm2'] if a else float(old['W_sep_relax_0_Jm2'])
        large.append(dict(gb=old['gb'],pot=old['pot'],n_fe=int(old['n_fe']),
                         area_A2=a['area_A2'] if a else float(old['area_A2']),
                         W_sep_relax_0_Jm2=w0,small_W_0_Jm2=base['W_sep_relax_Jm2'],
                         large_minus_small_0_Jm2=w0-base['W_sep_relax_Jm2'],
                         clean_source='rerun' if a else 'posted',
                         nh_large=a['n_h'] if a else 0,gamma_H_A2=a['gamma_H_A2'] if a else None,
                         n_h_lower=a['n_h_lower'] if a else None,n_h_upper=a['n_h_upper'] if a else None,
                         W_sep_H_large_Jm2=a['W_sep_relax_Jm2'] if a else None,
                         dW_sep_Jm2=a['dW_sep_Jm2'] if a else None,
                         W_sd_Jm2=a['W_sd_Jm2'] if a else None,
                         W_half_gap_Jm2=a['W_half_gap_Jm2'] if a else None))
    save_csv('gb_large_cells.csv',large)
    return dict(gb_clean=clean,gb_h_decohesion=small,gb_h_large=big,
                gb_large_cells=large,decomposition=pairs,split_sensitivity=tests)


def site_comparison(shifts):
    # Keep the original site probes separate from the new multi-H search.
    sites=csv_load('gb_site_dEQ.csv')
    fs={r['facet']:r['shift_meV'] for r in shifts}
    data=[]
    for i,s in enumerate(STUDY_GBS):
        v=[float(r['dEQ_GB_eV'])*1000. for r in sites if r['gb']==s['name']]
        f1=fs.get(s['surf_top'][1:-1])
        f2=fs.get(s['surf_bot'][1:-1])
        avg=(f1+f2)/2 if f2 is not None else None
        data.append(dict(label=f'G{i}',gb=s['name'],n_probes=len(v),mean_GB_meV=np.mean(v),
                         min_GB_meV=min(v),max_GB_meV=max(v),mean_two_facets_meV=avg,
                         difference_meV=np.mean(v)-avg if avg is not None else None))
    save_csv('site_comparison.csv',data)
    return data


def main():
    ledger=[]
    ep={}
    for path in sorted(POOLS.glob('*.npz')):
        if '.' in path.stem:
            raise ValueError(f'Unfinished pool {path.name}')
        ep[path.stem]=Endpoint(path.stem,ledger)
    plan=records()
    assert {r['key']:r['starts'] for r in plan}=={k:p.m for k,p in ep.items()}
    save_csv('run_plan.csv',plan)
    for r in ledger:
        reasons=[]
        if r['fe_fe']<1.95:
            reasons.append('FeFe')
        if r['fe_h']<1.15:
            reasons.append('FeH')
        if (r['h_h'] or 10)<1.10:
            reasons.append('HH')
        if r['max_nearest_fe']>2.50:
            reasons.append('detached')
        tol=.00401 if r['source']=='random' else 1e-4
        if r['max_component_eVA']>tol:
            reasons.append('force')
        assert r['accepted']==int(not reasons)
        r['rejection']='+'.join(reasons)
    save_csv('multistart_trials.csv',ledger)
    save_csv('endpoint_stats.csv',[p.stats() for p in ep.values()])
    surfaces,shifts=facets(ep)
    site_data=site_comparison(shifts)
    data=summaries(ep)
    data.update(bulk=BULK,surfaces=surfaces,facet_shifts=shifts,site_comparison=site_data)
    save_json('general_gb_results.json',data)
    (DATA/'checkpoints').mkdir(exist_ok=True)
    for s in STUDY_GBS:
        gb=s['name']
        sub={k:[r for r in data[k] if r['gb']==gb] for k in
             ('gb_clean','gb_h_decohesion','gb_h_large','gb_large_cells','decomposition','site_comparison','split_sensitivity')}
        save_json('checkpoints/'+gb+'.json',dict(inputs=INPUTS[gb],**sub))
    print(len(ep),'endpoints,',sum(p.m for p in ep.values()),'random starts,',
          sum(len(p.raw) for p in ep.values()),'accepted')
    print('Max absolute identity residual in J/m²',max(abs(r['residual_Jm2']) for r in data['decomposition']))


if __name__=='__main__':
    main()
