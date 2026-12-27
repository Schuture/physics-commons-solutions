"""Full-field participation and pair distances with draw-level paired bootstrap."""
from statistics_mx import resample,rng,quant,write,BASE,DATA,TW,read
from pathlib import Path
import numpy as np
import argparse,json,csv

jobs={6:{6:64,9:48,12:32,15:24,18:16,21:16,24:14,27:15},
      8:{6:40,9:32,12:24,15:16,18:14},10:{6:24,9:16,12:12}}
def names():
    for N,sizes in jobs.items():
        for P,n in sizes.items():yield N,P,n,'N%02dP%02d'%(N,P)
def process(directory,saved,out,partial):
    rows=[]
    shell=[]
    for N,P,n,name in names():
        fn=directory/(name+'.csv')
        if partial and (not fn.exists() or not fn.stat().st_size):continue
        with fn.open() as stream:
            fields=list(csv.DictReader(stream))
        # Check the prefix, all tagged roots including any empty draws.
        with (saved/(name+'.jsonl')).open() as stream:
            meta=json.loads(next(stream))
            expected=[]
            for i in range(n):
                _,j,size,z=json.loads(next(stream))
                assert i==j and int(size)==(P//3)**3
                expected.extend((i,r,*v) for r,v in enumerate(z))
        if partial and len(fields)!=len(expected):continue
        assert len(fields)==len(expected)>0
        mx=max(float(f['match']) for f in fields)
        e=max(float(f['normerr']) for f in fields)
        assert max(mx,e)<1e-8
        c=sorted(k for k in fields[0] if k.startswith('shell'))
        z=np.zeros((n,8+len(c)))
        for r,record in zip(fields,expected):
            assert list(map(int,[r['N'],r['P'],r['draws'],r['draw'],r['root']]))==[N,P,n,*record[:2]]
            _,_,eta,a,b,d,h,t,I=record
            W=a/(8*eta**2)
            v=np.linalg.norm([b,d,h])/(a*TW)
            assert np.allclose([float(r[k]) for k in ['weight','speed','source_ipr']],
                             [W,v,I],rtol=1.e-7,atol=1.e-11)
            y=np.array([float(r[k]) for k in c])
            assert min(y)>-1.e-8 and abs(y.sum()-1)<1e-8
            ipr,ms,tail=[float(r[k]) for k in ['ipr','rms2','tail']]
            assert abs(y[0]-ipr)<1.e-9 and 0<=ms<=.75*P**2
            z[record[0]]+=float(r['weight'])*np.r_[1,ipr,ms,tail,I,v,v*ms,v*ipr,y]
        a=np.loadtxt(directory/(name+'_first.txt')).reshape(P,P,P)
        assert abs(a.sum()-1)<1.e-10 and np.min(a)>=0
        assert np.ravel_multi_index((P//2,)*3,a.shape)==a.argmax()
        assert abs((a*a).sum()-float(fields[0]['ipr']))<1.e-10
        def stats(t):
            w,b,ms,tail,I,v,vms,vb=t.T[:8]
            return np.column_stack([b/w,np.sqrt(ms/w),tail/w,I/w,v*(P/3)**3,
                                    np.sqrt(vms/v),vb/v,t[:,8:]/w[:,None]])
        point=stats(z.mean(0,keepdims=True))[0]
        bt=stats(resample(z,rng(('fields',N,P,n))))
        assert np.isfinite(bt).all()
        low,high=quant(bt)
        r=dict(N=N,P=P,n=n,nroot=len(fields),empty=sum(z[:,0]==0),
            max_match=mx,max_normerr=e,weight_share=max(z[:,0])/sum(z[:,0]),
            velocity_share=max(z[:,5])/sum(z[:,5]),order_rms_lo=np.sqrt(P**2-9)/2,
            order_ipr_hi=(P/3)**-3)
        for j,k in enumerate(['ipr','rms','tail','source_ipr','g','rms_g','ipr_g']):
            r[k]=point[j]
            r[k+'_lo']=low[j]
            r[k+'_hi']=high[j]
        rows.append(r)
        for i in range(len(c)):
            shell.append(dict(N=N,P=P,n=n,r=i,prob=point[7+i],
                   low=low[7+i],high=high[7+i]))
    write(out,'field',rows);write(out,'shell',shell)
    print('first tagged draws in fixed runs, counts, roots',sum(r['n'] for r in rows),sum(r['nroot'] for r in rows))
    print('maximum source identity error, norm error',max(r['max_match'] for r in rows),max(r['max_normerr'] for r in rows))
    print('N P n roots  IPR  RMS RMS_lo RMS_hi ordered_lower  tail  sourceIPR   g  rms_g')
    for r in rows:
        print(*(r[k] for k in ['N','P','n','nroot']),*['%.6g'%r[k] for k in
                ['ipr','rms','rms_lo','rms_hi','order_rms_lo','tail','source_ipr','g','rms_g']])

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--input',type=Path,default=DATA/'field')
    p.add_argument('--saved',type=Path,default=DATA/'spaced3')
    p.add_argument('--output',type=Path,default=BASE/'results')
    p.add_argument('--partial',action='store_true')
    a=p.parse_args()
    a.output.mkdir(parents=True,exist_ok=True)
    process(a.input,a.saved,a.output,a.partial)
