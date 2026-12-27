"""Independent standard-library check of the arithmetic, typical and count statistics.
Also produce empirical level-weighted quantiles and high-speed contributions.
Run after the reductions. Uses no functions from the matrix or bootstrap code.
"""
from pathlib import Path
import json, csv, math, argparse

def read_data(f):
    with f.open() as stream:
        meta=json.loads(next(stream))
        return meta,[json.loads(row) for row in stream]

def get(f):
    with f.open() as stream:
        return list(csv.DictReader(stream))

def values(roots, kappa=None):
    for eta,af,x,y,z,*_ in roots:
        rate=math.hypot(x,y,z)/(2*math.pi*math.sqrt(3)*af)
        assert af>0 and rate>0
        if kappa:
            assert abs(eta)<kappa
            yield rate,af/(2*kappa)
        else:
            assert eta>=.125
            yield rate,af/(8*eta*eta)

def summarize(pairs,scale,P,record,pre=''):
    pairs=sorted(pairs)
    weight=math.fsum(w for _,w in pairs)
    flux=math.fsum(v*w for v,w in pairs)
    typical=math.exp(math.fsum(w*math.log(v) for v,w in pairs)/weight)
    spacing=1/(weight*scale)
    expect=dict(dos=1/(spacing*P**3),g=scale*flux,typ=typical/spacing)
    if pre=='':
        assert int(record['roots'])==len(pairs)
    for key,x in expect.items():
        got=float(record[pre+key])
        assert abs(got/x-1.)<5.e-12,(key,record,x)
        discrepancy.append(abs(got/x-1.))
    # empirical speed scaled by the ensemble mean spacing
    q={}
    for quantile in [.50,.95,.99]:
        c=0.
        for v,w in pairs:
            c+=w
            if c>=quantile*weight:
                q['q%d'%round(quantile*100)]=v/spacing
                break
    q['share_over_0.01']=math.fsum(w for v,w in pairs if v/spacing>.01)/weight
    q['share_over_one']=math.fsum(w for v,w in pairs if v/spacing>1.)/weight
    # Integrate exactly the fastest 5% of the empirical spectral mass,
    # splitting weight of the last included root.
    rem=.05*weight
    total=0.
    for v,w in reversed(pairs):
        take=min(rem,w)
        total+=take*v
        rem-=take
        if rem<=0:break
    q['fastest5_response_share']=total/flux
    q['max_individual_weight']=max(w for v,w in pairs)/weight
    q['max_individual_speed_scaled']=pairs[-1][0]/spacing
    return {**expect,**q}

def analyze(path,out):
    summary=[]
    for rec in get(out/'random.csv'):
        name=rec['group']
        N,A,P=[int(rec[i]) for i in ['N','A','P']]
        p=float(rec['p'])
        m,rows=read_data(path/name/('N%02dP%02d.jsonl'%(N,P)))
        use=[r for r in rows if r[0]==p]
        assert len(use)==int(rec['draws'])
        pairs=[pair for prob,j,n,z in use for pair in values(z)]
        ans=summarize(pairs,p*(P//A)**3/len(use),P,rec)
        summary.append(dict(group=name,N=N,P=P,p=p,w='',draws=len(use),roots=len(pairs),**ans))
    for rec in get(out/'phase.csv'):
        N,P=int(rec['N']),int(rec['P'])
        pairs,control=[],[]
        files=list((path/'phase').glob('T%02dP%02dJ*.jsonl'%(N,P)))
        n=0
        for f in sorted(files):
            m,rows=read_data(f)
            assert len(rows)==m['draws']
            n+=len(rows)
            for j,root,diag in rows:
                pairs.extend(values(root))
            control.extend(values(m['ordered']))
        assert n==int(rec['draws'])
        ans=summarize(pairs,(P//3)**3/n,P,rec)
        summary.append(dict(group='phase',N=N,P=P,p=1,w='',draws=n,roots=len(pairs),**ans))
        ans=summarize(control,1/len(files),P,rec,'common_')
        summary.append(dict(group='phase_ordered',N=N,P=P,p=1,w='',draws=len(files),roots=len(control),**ans))
    for rec in get(out/'scan.csv'):
        N,P,w=int(rec['N']),int(rec['P']),float(rec['w'])
        m,rows=read_data(path/'scan'/('S%02dP%02d.jsonl'%(N,P)))
        use=[z for j,width,z,diag in rows if width==w]
        assert len(use)==int(rec['draws'])
        pairs=[pair for z in use for pair in values(z,m['kappa'])]
        ans=summarize(pairs,1/len(use),P,rec)
        summary.append(dict(group='scan',N=N,P=P,p=1,w=w,draws=len(use),roots=len(pairs),**ans))
    with (out/'speeds.csv').open('w',newline='') as stream:
        reader=csv.DictWriter(stream,fieldnames=summary[0].keys(),lineterminator='\n')
        reader.writeheader()
        reader.writerows(summary)
    print('statistic comparisons',len(discrepancy),'max relative difference %.9g'%max(discrepancy))
    print('group P median q95 q99 tail>0.01 tail>1 fast5_share max_root_weight max')
    for r in summary:
        if r['group'] not in ('phase','phase_ordered','spaced3') or r['N']!=6:continue
        print(r['group'],r['P'],*['%.7g'%x for x in list(r.values())[-8:]])

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    base=Path(__file__).resolve().parents[1]
    parser.add_argument('--input',type=Path,default=base/'data')
    parser.add_argument('--output',type=Path,default=base/'results')
    p=parser.parse_args()
    discrepancy=[]
    analyze(p.input,p.output)
