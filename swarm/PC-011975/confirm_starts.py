"""Extra checks wherever the three original starts did not agree.

Use displacements based on starting catalogs, including alternate sky
solutions if the confirmed GR peak was reached via one. Preserve the original trials and report
any higher objective. See verify.py for the direct likelihood check.
"""
import argparse
import json
import numpy as np

import experiment_c as c
import lisa_model as lm
from refit import Problem, NoiseProfile
from relocation import write_json


def needed(audits):
    for case in c.cases():
        i = c.name(case)
        if i not in audits:
            continue
        for tag,t in audits[i].items():
            if not set(t['primary_starts'])<=set(t['agree']):
                yield case,tag


def problem(case,tag,group):
    days,key,K,m = case
    d,f,df,nom,src,v,*_ = c.generate(case)
    if tag in ('GR','GF'):
        return Problem(d,f,df,src,None if tag=='GR' else key,noise=NoiseProfile(f,K)),v
    e = np.asarray(group['GR']['eta'])
    S = lm.noise_psd_aet(f,*e[:3],e[3:],lm.make_bspline_basis(f,K))
    if tag=='PP':
        d = d - lm.mbhb_tdi_demod(f,np.array(group['GR']['x'][11:]))
        src = src[:1]
    return Problem(d,f,df,src,key,psd=S,use_t=tag!='noT'),v


def run(resume=False,partial=False):
    audits = json.loads((c.DATA/'expC_fits.json').read_text())
    if not partial:
        assert len(audits)==22
    path = c.DATA/'independent_starts.json'
    saved = json.loads(path.read_text()) if resume and path.exists() else {}
    out = {}
    for case,tag in needed(audits):
        i = c.name(case)
        record = audits[i][tag]
        group = out.setdefault(i,{})
        if tag in saved.get(i,{}) and saved[i][tag]['reference_logpost']==record['logpost']:
            group[tag] = saved[i][tag]
            continue
        prob,v = problem(case,tag,audits[i])
        base = prob.pack(v)
        route = 'injection'
        if tag=='GR':
            modes = [k for k in record['starts'] if k.startswith('sky_')]
            if modes:
                top = max(modes,key=lambda k:record['starts'][k]['logpost'])
                if record['starts'][top]['logpost']>record['logpost']-c.TOL_LOG:
                    base = np.array(record['starts'][top]['x0'])
                    route = top
        row = dict(reference_logpost=record['logpost'],trials=[])
        for scale in ([-.3,.3,-.12,.12,-.06,.06] if route!="injection" else [-.6,.6,-.3,.3,-.12,.12]):
            x = c.shifted(base,prob.nb,scale)
            if prob.nb:
                x[0] += scale*(.2*v if v else .0005)
            ans = prob.fit(x,tol=2e-4,maxiter=275 if tag=="GR" else 100,damping=1e-6)
            trial = ans.summary(gr=tag=='GR',vectors=True)
            delta = -ans.obj-record['logpost']
            trial.update(x0=x.tolist(),scale=scale,delta_logpost=delta,route=route)
            if prob.nb:
                trial['delta_z'] = ans.z-record['z']
            print(i,tag,scale,f'objective change {delta:.3g}, score {ans.score:.3g}',flush=True)
            row['trials'].append(trial)
            if delta>c.TOL_LOG:
                raise ValueError(f'Higher peak for {i} {tag}. Investigate before summarizing.')
            if sum(abs(t['delta_logpost'])<c.TOL_LOG and t['score_norm']<.001
                   for t in row['trials'])>=2:
                break
        group[tag] = row
        write_json(path,out)
    write_json(path,out)


if __name__=='__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--resume',action='store_true',help='keep completed tests for the same optima')
    ap.add_argument('--partial',action='store_true',help='run on completed C cases only')
    args = ap.parse_args()
    run(args.resume,args.partial)
