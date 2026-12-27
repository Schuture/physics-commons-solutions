"""Audit the archived results offline using NumPy and the files alone.

No optimizer or table-building function is called. Optionally regenerate
all random starting coordinates with --seeds (also requires SciPy). For
a direct LAMMPS energy check, run recheck_energies.py separately.
"""
from __future__ import annotations

import argparse
import csv
import json
from collections import Counter,defaultdict
from functools import lru_cache
from pathlib import Path
import numpy as np

D=Path(__file__).resolve().parent/'data'
C=16.02176634
MODELS=['pace','nqc','wen','kumar']
BULK=json.loads((D/'bulk_cache.json').read_text())


def read(name):
    with (D/name).open() as f:
        return list(csv.DictReader(f))


def close(a,b,tol=2.e-9):
    assert abs(float(a)-float(b))<tol,(a,b)


def askey(r):
    return r['label'],r['pot'],int(r['n_h'])


@lru_cache(None)
def cell(label,model):
    fname=label+'_'+('pace' if model=='nqc' else model)
    with np.load(D/'cells'/(fname+'.npz'),allow_pickle=False) as f:
        return dict(f)


def measure_selected(x,nfe,box,row):
    """Cross-check the coordinate screen by direct minimum-image distances."""
    def nearest(a,b,self_pairs=False):
        values=[]
        for t in range(0,len(a),64):
            delta=a[t:t+64,None,:]-b[None,:,:]
            delta[:,:,:2]-=np.rint(delta[:,:,:2]/box[:2])*box[:2]
            rr=np.einsum('ijk,ijk->ij',delta,delta)
            if self_pairs:
                j=np.arange(len(rr))
                rr[j,j+t]=min(box[:2])**2
            values.extend(np.sqrt(rr.min(axis=1)))
        return min(values),max(values)
    fe,h=x[:nfe],x[nfe:]
    close(nearest(fe,fe,True)[0],row['fe_fe'])
    lo,hi=nearest(h,fe)
    close(lo,row['fe_h'])
    close(hi,row['max_nearest_fe'])
    if len(h)>1:
        close(nearest(h,h,True)[0],row['h_h'])
    assert np.all((x[:,2]>0.)&(x[:,2]<box[2]))


def check_pools(seeds):
    if seeds:
        from search import sites,seed_for
    ledger=defaultdict(list)
    for r in read('multistart_trials.csv'):
        ledger[r['key']].append(r)
    plan={r['key']:r for r in read('run_plan.csv')}
    stats={r['key']:r for r in read('endpoint_stats.csv')}
    assert set(plan)==set(stats)==set(ledger)
    assert len(plan)==480 and sum(int(r['starts']) for r in plan.values())==7512
    assert Counter(r['role'] for r in plan.values())=={'primary':368,'partition_test':112}
    for folder in ['pools','refined']:
        assert set(plan)=={p.stem for p in (D/folder).glob('*.npz')}
    ene,distrib,batches,counts,forces={},{},{},{},{}
    starts=accepted=retries=0
    reasons=Counter()
    for key,rec in sorted(plan.items()):
        label,pot,suffix=key.split('_')
        b,n=suffix[0],int(suffix[1:])
        assert (label,pot,b,n)==(rec['label'],rec['pot'],rec['branch'],int(rec['n_h']))
        c=cell(label,pot)
        fe,box=c[b],c['box']
        nfe=len(fe)
        e0=float(c['e'+b])
        zero=f'{label}_{pot}_{b}0'
        ene[zero]=e0
        distrib[zero]=np.array([e0])
        batches[zero]=(distrib[zero],distrib[zero])
        counts[zero]=(0,0)
        f=stats[key]
        close(f['E0_eV'],e0)
        with np.load(D/'pools'/(key+'.npz'),allow_pickle=False) as raw:
            m=int(rec['starts'])
            assert m==int(f['attempted'])==len(raw['energy'])
            h=raw['start']
            assert h.shape==(m,n,3) and np.unique(h.reshape(m,-1),axis=0).shape[0]==m
            assert raw['final'].shape==(m,nfe+n,3) and np.isfinite(raw['final']).all()
            if seeds:
                for i in range(m):
                    seed=seed_for(label,pot,b,n,i)
                    coords=sites(fe,box,float(c['z']),b,n,seed)
                    assert np.max(np.abs(h[i]-coords))<1.e-9,(key,i)
            if pot=='nqc':
                with np.load(D/'pools'/(key.replace('_nqc_','_pace_')+'.npz')) as q:
                    assert np.array_equal(q['start'],h),key
            rows=ledger[key]
            good=[]
            retry=dict(zip(raw['retry_index'],raw['before_fmax'])) if 'retry_index' in raw else {}
            retries+=len(retry)
            for i,r in enumerate(rows):
                israndom=i<m
                assert (r['source']=='random')==israndom
                assert int(r['n_fe'])==nfe and int(r['n_h'])==n and r['branch']==b
                close(float(r['E_eV'])-float(r['relative_eV']),e0)
                if israndom:
                    assert i==int(r['index']) and not int(r['selected'])
                    close(raw['energy'][i],r['E_eV'])
                    close(raw['fmax'][i],r['max_component_eVA'])
                    if i in retry:
                        close(r['fmax_before_retry_eVA'],retry[i])
                    else:
                        assert not r['fmax_before_retry_eVA']
                tol=.00401 if israndom else 1.e-4
                accept=(float(r['fe_fe'])>=1.95 and float(r['fe_h'])>=1.15 and
                        float(r['h_h'] or '100')>=1.10 and float(r['max_nearest_fe'])<=2.50
                        and float(r['max_component_eVA'])<=tol)
                assert bool(int(r['accepted']))==accept and bool(r['rejection'])!=accept
                if israndom:
                    good.append(accept)
                    if not accept:
                        reasons[r['rejection']]+=1
            valid=np.array(good)
            accepted+=sum(good)
            starts+=m
            x=raw['energy'][valid]
            assert len(x)==int(f['accepted']) and len(x)>1
            close(min(x),f['min_eV'])
            close(max(x),f['max_eV'])
            close(np.std(x),f['sd_eV'])
            counts[key]=(m,len(x))
            distrib[key]=x
            e=raw['energy'].copy()
            e[~valid]=np.nan
            batches[key]=(e[:m//2],e[m//2:])
            assert all(np.isfinite(a).any() for a in batches[key]),key
            first=int(np.nanargmin(e))
            with np.load(D/'refined'/(key+'.npz'),allow_pickle=False) as tight:
                assert np.array_equal(tight['start'][0],raw['final'][first])
                assert tight['index'][0]==first and tight['source'][0]=='own'
                assert len(rows)==len(tight['energy'])+m
                for j,r in enumerate(rows[m:]):
                    assert int(r['accepted'])==int(tight['valid'][j])
                    close(r['E_eV'],tight['energy'][j])
                    close(r['max_component_eVA'],tight['fmax'][j])
                    assert r['source']==tight['source'][j] and int(r['index'])==tight['index'][j]
                pick=int(tight['pick'])
                assert pick==np.argmin(np.where(tight['valid'],tight['energy'],np.inf))
                assert [i for i,r in enumerate(rows[m:]) if int(r['selected'])]==[pick]
                assert tight['final'][pick].shape==(nfe+n,3)
                assert np.isfinite(tight['final'][pick]).all()
                measure_selected(tight['final'][pick],nfe,box,rows[m+pick])
                ene[key]=float(tight['energy'][pick])
                forces[key]=float(tight['fmax'][pick])
                close(ene[key],f['selected_eV'])
                close(forces[key],f['max_component_eVA'])
                assert ene[key]<=min(x)+1.e-7
    print(len(plan),'pools,',starts,'random starts,',accepted,'accepted,',retries,'continued')
    print('Random exclusions',dict(reasons))
    return ene,distrib,batches,counts,forces


def check_tables(ene,distrib,batches,counts,forces):
    clean=read('gb_clean_summary.csv')
    assert len(clean)==28
    small=read('gb_h_decohesion.csv')
    large=read('gb_h_large.csv')
    assert len(small)==108 and len(large)==4
    primary={askey(r):r for r in small+large}
    assert len(primary)==112
    assert all(sum(r['pot']==pot for r in small)==27 for pot in MODELS)
    splits=read('split_sensitivity.csv')
    assert len(splits)==172
    assert len({(askey(r),int(r['n_h_lower'])) for r in splits})==len(splits)
    assert {askey(r) for r in splits if r['reason']=='primary'}==set(map(askey,small))
    assert {askey(r) for r in splits if 'transfer_one_to_L' in r['reason']}=={
        askey(r) for r in small if r['label'] in ('G4','G6')}
    used=set()
    for r in small+large+splits:
        label,pot,n=askey(r)
        k=int(r['n_h_lower'])
        assert k+int(r['n_h_upper'])==n
        if r.get('reason','primary')=='primary':
            assert k==n//2
        c=cell(label,pot)
        assert len(c['G'])==len(c['L'])+len(c['U'])
        area=np.prod(c['box'][:2])
        close(r['area_A2'],area)
        close(r['gamma_H_A2'],n/area)
        keys=[f'{label}_{pot}_{b}{m}' for b,m in zip('GLU',[n,k,n-k])]
        used.update(keys)
        for b,key in zip('GLU',keys):
            assert key==r[b+'_key']
            assert counts[key]==(int(r[b+'_starts']),int(r[b+'_accepted']))
            close(ene[key],r['E_'+b+'_eV'])
        g,l,u=[ene[t] for t in keys]
        w0=C*(c['eU']+c['eL']-c['eG'])/area
        dw=C*((u-c['eU'])+(l-c['eL'])-(g-c['eG']))/area
        close(dw,r['dW_sep_Jm2'])
        close(w0+dw,r['W_sep_relax_Jm2'])
        if 'reason' not in r:
            close(w0,r['W_sep_0_Jm2'])
            close((u+l-g)*C/area,r['W_sep_relax_Jm2'])
            close((g-c['eG']),r['pe_eq_minus_clean_eV'])
            close((u+l-c['eG']),r['pe_split_minus_clean_eV'])
            close((u+l-c['eU']-c['eL']),r['surface_increment_eV'])
            close(C/area*sum(s*min(distrib[t]) for t,s in zip(keys,[-1,1,1])),r['W_random_Jm2'])
            close(max(forces[t] for t in keys),r['max_component_eVA'])
            # Reassemble all combinations in a different order for the quantiles.
            pairs=np.add.outer(distrib[keys[2]],distrib[keys[1]])
            draws=np.subtract.outer(pairs,distrib[keys[0]]).ravel()*C/area
            for field,v in zip(['W_p10_Jm2','W_median_Jm2','W_p90_Jm2'],
                               np.percentile(draws,[10,50,90])):
                close(r[field],v)
            close(abs(float(r['W_half1_Jm2'])-float(r['W_half2_Jm2'])),r['W_half_gap_Jm2'])
            # Independent rank recursion for the half-size subset minima
            # (without replacement). Include multiplicities for ties.
            mu,variance=0.,0.
            for t,b,sign in zip(keys,'GLU',[-1,1,1]):
                vals=np.sort(distrib[t])
                m=len(vals)
                k=m//2
                assert int(r[b+'_subset_size'])==k
                assert int(r[b+'_within_1meV'])==sum(vals<=ene[t]+.001)
                weight,remaining=[],1.
                for i in range(m-k+1):
                    prob=remaining*k/(m-i)
                    weight.append(prob)
                    remaining-=prob
                vals=vals[:len(weight)]
                avg=np.average(vals,weights=weight)
                mu+=sign*avg
                variance+=np.average((vals-avg)**2,weights=weight)
            close(mu*C/area,r['W_subset_mean_Jm2'])
            close(np.sqrt(variance)*C/area,r['W_subset_sd_Jm2'])
        else:
            close(w0+dw-float(primary[askey(r)]['W_sep_relax_Jm2']),r['change_from_primary_Jm2'])
        sd=C/area*np.sqrt(sum(np.var(distrib[t]) for t in keys))
        close(sd,r['W_sd_Jm2'])
        lo=(min(distrib[keys[1]])+min(distrib[keys[2]])-max(distrib[keys[0]]))*C/area
        hi=(max(distrib[keys[1]])+max(distrib[keys[2]])-min(distrib[keys[0]]))*C/area
        close(lo,r['W_min_Jm2'])
        close(hi,r['W_max_Jm2'])
        for j in [0,1]:
            val=C/area*sum(s*np.nanmin(batches[t][j]) for t,s in zip(keys,[-1,1,1]))
            close(val,r[f'W_half{j+1}_Jm2'])
    assert all(t in used for t in forces if t[0]!='F')
    for r in clean:
        c=cell(r['label'],r['pot'])
        close((c['eU']+c['eL']-c['eG'])*C/np.prod(c['box'][:2]),r['W_sep_relax_Jm2'])
    original={(r['gb'],r['pot'],int(r['n_h'])):r for r in read('posted_energies.csv')}
    same={askey(r):r for r in splits if int(r['posted_split'])}
    assert len(same)==108
    for r in read('change_from_posted.csv'):
        label,pot,n=askey(r)
        now=primary[askey(r)]
        orig=original[r['gb'],pot,n]
        x=same[askey(r)]
        assert int(x['n_h_lower'])==int(orig['n_h_lower'])
        close(x['W_sep_relax_Jm2'],r['W_at_posted_split_Jm2'])
        old_s=float(orig['pe_split_minus_clean_eV'])
        new_s=float(x['E_L_eV'])+float(x['E_U_eV'])-float(now['E_G0_eV'])
        close(old_s-new_s,r['lower_S_at_posted_split_eV'])
        close((old_s-float(now['pe_eq_minus_clean_eV']))*C/float(now['area_A2']),
              r['W_with_posted_products_new_G_Jm2'])
        close(float(now['W_sep_relax_Jm2'])-float(x['W_sep_relax_Jm2']),r['primary_minus_posted_split_Jm2'])
        ds=float(orig['pe_split_minus_clean_eV'])-float(now['pe_split_minus_clean_eV'])
        dg=float(orig['pe_eq_minus_clean_eV'])-float(now['pe_eq_minus_clean_eV'])
        close(ds,r['lower_S_eV'])
        close(dg,r['lower_G_eV'])
        close(float(now['W_sep_relax_Jm2'])-dg*C/float(now['area_A2']),r['W_with_old_G_Jm2'])
    for r in read('review_check.csv'):
        now=next(v for v in small if v['gb']==r['gb'] and v['pot']=='pace' and v['n_h']==r['n_h'])
        old=original[r['gb'],'pace',int(r['n_h'])]
        keys=[now[b+'_key'] for b in 'GLU']
        if r['stage']=='selected':
            g,l,u=[ene[t] for t in keys]
        else:
            g,l,u=[np.nanmin(np.concatenate(batches[t])[:int(r['stage'])]) for t in keys]
        e0=float(now['E_G0_eV'])
        close(float(old['pe_split_minus_clean_eV'])+e0-l-u,r['lower_S_eV'])
        close(float(old['pe_eq_minus_clean_eV'])+e0-g,r['lower_G_eV'])
        close((l+u-g)*C/float(now['area_A2']),r['W_with_new_G_Jm2'])
        close((l+u-e0-float(old['pe_eq_minus_clean_eV']))*C/float(now['area_A2']),r['W_with_old_G_Jm2'])
    for r in read('decomposition.csv'):
        l,n=r['label'],int(r['n_h'])
        p,q=[primary[l,pot,n] for pot in ['pace','nqc']]
        diff=float(q['W_sep_relax_Jm2'])-float(p['W_sep_relax_Jm2'])
        close(diff,r['N_minus_P_Jm2'])
        close(diff,C*float(r['gamma_H_A2'])*(float(r['dT_G_meV'])-float(r['dT_S_meV']))/1000.)
    fs=read('facet_shifts.csv')
    assert len(fs)==8 and len(read('surface_search.csv'))==32
    for r in fs:
        for pot in MODELS:
            key='F'+r['facet']+'_'+pot+'_F'
            t=BULK[pot]['E_ins_T_eV']-ene[key+'1']+ene[key+'0']
            close(t,r[pot+'_trap_eV'])
            hits=sum(distrib[key+'1']<=ene[key+'1']+.001)
            assert hits==int(r[pot+'_hits'])
        close(1000.*(float(r['nqc_trap_eV'])-float(r['pace_trap_eV'])),r['shift_meV'])
    print('Verified',len(primary),'loaded works,',len(splits)-len(small),'additional partitions and 32 facet searches')


def check_single_points(ene,forces):
    report=read('single_points.csv')
    assert set(ene)=={r['key'] for r in report} and len(ene)==len(report)
    for r in report:
        key=r['key']
        close(ene[key],r['E_stored_eV'])
        close(ene[key],r['E_run0_eV'],1.e-6)
        if key in forces:
            close(r['max_component_eVA'],forces[key],1.e-6)
    print('Checked',len(report),'archived single-point energy records')
    # The review audit includes all random trials, even those rejected.
    running={(r['key'],int(r['index'])):r for r in read('multistart_trials.csv') if r['source']=='random'}
    audit=read('review_single_points.csv')
    assert len(audit)==672 and len({(r['key'],r['index']) for r in audit})==672
    for r in audit:
        trial=running[r['key'],int(r['index'])]
        close(r['E_stored_eV'],trial['E_eV'])
        close(r['E_run0_eV'],trial['E_eV'],1.e-6)
        close(r['max_component_eVA'],trial['max_component_eVA'],1.e-5)
    print('Checked',len(audit),'archived review single-point records')
    if (D/'all_random_single_points.csv').is_file():
        records=read('all_random_single_points.csv')
        keys=[(r['key'],int(r['index'])) for r in records]
        assert set(keys)==set(running) and len(keys)==len(running)
        for key,r in zip(keys,records):
            trial=running[key]
            close(r['E_stored_eV'],trial['E_eV'])
            close(r['E_run0_eV'],trial['E_eV'],1.e-6)
            close(r['max_component_eVA'],trial['max_component_eVA'],1.e-5)
            close(float(r['E_run0_eV'])-float(r['E_stored_eV']),r['difference_eV'])
        print('Checked',len(keys),'archived random single-point records')



def check_reference_tests():
    # Energy reproduction and mass balance of the additional CG products.
    cuts=read('posted_cut_check.csv')
    assert len(cuts)==8
    for r in cuts:
        l,p,n=askey(r)
        c=cell(l,p)
        tag='' if l=='G6' and n==12 else '_'+str(n)
        with np.load(D/f'posted_cut_{l}_{p}{tag}.npz') as f:
            assert int(f['compatible'])==int(r['same_count'])==1
            assert len(c['G'])+n==len(f['G'])==len(f['L'])+len(f['U'])
            assert len(c['L'])==int(r['clean_lower_Fe'])==int(r['posted_recipe_lower_Fe'])
            for side,count in [('L',int(r['n_h_lower'])),('U',int(r['n_h_upper']))]:
                assert len(f[side])==len(c[side])+count
                with np.load(D/'refined'/f'{l}_{p}_{side}{count}.npz') as t:
                    j,=np.where((t['source']=='posted_cut')&(t['index']==-n))[0]
                    assert np.array_equal(t['start'][j],f[side])
            close(f['eG']-c['eG'],r['replay_G_eV'])
            close(f['eL']+f['eU']-c['eG'],r['replay_S_eV'])
            for side in ['G','S']:
                close(r['posted_'+side+'_eV'],r['replay_'+side+'_eV'],5.1e-6)
    test=read('clean_kumar_G6_check.csv')
    c=cell('G6','kumar')
    close(c['eG'],test[0]['E_eV'])
    with np.load(D/'clean_kumar_G6_check.npz') as f:
        close(f['eG'],test[-1]['E_eV'])
        close(f['force'],test[-1]['max_component_eVA'])
        assert f['force']<1e-4 and len(f['G'])==len(c['G'])
        assert sum(f['G'][:,2]<c['z'])==len(c['L'])
    for r in test:
        w=C*(c['eL']+c['eU']-float(r['E_eV']))/np.prod(c['box'][:2])
        close(w,r['W0_Jm2'])
        close(w-float(test[0]['W0_Jm2']),r['W0_change_Jm2'])
        close(float(test[0]['W0_Jm2'])-w,r['deltaW_change_Jm2'])
    print('Checked eight replayed cuts and the clean G6 Kumar reference')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--seeds',action='store_true',help='rebuild random H input coordinates with search.py')
    p.add_argument('--skip-single-points',action='store_true',help='run before the separate LAMMPS check')
    args=p.parse_args()
    if not __debug__:
        raise RuntimeError('Enable Python assertions')
    checks=check_pools(args.seeds)
    check_tables(*checks)
    check_reference_tests()
    if not args.skip_single_points:
        check_single_points(checks[0],checks[4])
    print('Offline checks passed')
