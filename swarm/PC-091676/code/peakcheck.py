"""Program one synchronous event in a preexisting finite gas; verify the
realized peak and the change of ordinary measured bins with ball arithmetic.
Design is optional. Input to certification is a saved dyadic-valued launch.
"""
from paircheck import OUT,ac,acb,arb,ctx,boundary,pair,check,tight,direct
from ensemble import time,np,argparse
import json
ctx.threads=1
def choose(z,zet,y,x,k):
    # A local optimizer suffices for this example. Select k of its small
    # signed margins; this is a deterministic numerical trial, not the proof.
    G=np.abs(z[:,None]-z)
    np.fill_diagonal(G,1.)
    G=np.log(abs(z[:,None]-z.conj())/G)
    np.fill_diagonal(G,0.)
    h=2*z.imag*(x-y)-np.log(abs(zet))
    s=np.where(x>y,1.,-1.)
    for _ in range(30*len(s)):
        d=s*(h-G@s)
        i=np.argmin(d)
        if d[i]>=0:return np.sort(np.argsort(d)[:k])
        s[i]*=-1
    raise RuntimeError('unstable')
def ratio(z,h,nodes):
    # Pull (1,1) back through the dressing matrix of the remaining poles.
    a=b=acb(1)
    for (u,v,w),t in zip(h[::-1],nodes[::-1]):
        c=acb(0,2*t.imag)/(z-t)
        a,b=a+c*(u*a+v*b),b+c*(v.conjugate()*a+w*b)
    return b/a
def design(n,k):
    with np.load(OUT/f'pair_instance_{n}_0.npz') as f:
        z,zet,y,L=f['poles'],f['zet'],f['yA'],float(f['length'])
    x=-L/2
    selected=choose(z,zet,y,x,k)
    mask=np.ones(n,bool);mask[selected]=False
    h=[]
    val=direct(z[mask],zet[mask],y[mask],0.,x,8*n+512,h)
    check(val is not None and val.is_finite() and val.rad()<arb('1e-15'))
    print('rest',float(abs(val)),k,'target modulus',float(abs(val+2*z[selected].imag.sum())),flush=True)
    pts=list(map(ac,z[mask]))
    trial=zet.copy()
    for i in selected:
        t=ac(z[i])
        a=ratio(t,h,pts)*(-2*t.imag*arb(float(y[i]))-2j*t*arb(x)).exp()
        check(a.is_finite() and a.rad()<abs(a)*arb('1e-20'))
        trial[i]=complex(a.mid())
    print('selected',selected,'max log error',max(abs(np.log(abs(trial/zet)))),flush=True)
    return trial
def proof(n,k,values,full):
    with np.load(OUT/f'pair_instance_{n}_0.npz') as f:
        z,zet,y,L=f['poles'],f['zet'],f['yA'],float(f['length'])
    ctx.prec=8*n+512
    check(values.dtype==np.dtype('complex128') and values.shape==z.shape==y.shape==zet.shape==(n,))
    check(arb(L)>0)
    h=list(map(ac,z));u=list(map(ac,zet));v=list(map(ac,values))
    check(all(a.imag>0 for a in h) and all(abs(t)>0 for t in u+v))
    check(all(abs(t-w)>0 for j,t in enumerate(h) for w in h[:j]))
    sel=[j for j in range(n) if v[j]!=u[j]]
    check(len(sel)==k)
    d=[abs((abs(v[j])/abs(u[j])).log()) for j in sel]
    r=[a/(2*h[j].imag) for a,j in zip(d,sel)]
    F=lambda a: int(a.upper().ceil().unique_fmpz())
    out=dict(n=n,k=k,changed=sel,max_log_ceil=F(max(d)),max_position_ceil=F(max(r)),
             aligned_sum=tight(sum(2*h[j].imag for j in sel)))
    for name,a in [('before',zet),('after',values)]:
        val=direct(z,a,y,0.,-L/2,8*n+512)
        check(val is not None and val.is_finite())
        out[name]=tight(abs(val))
        print(name,'|q|',out[name],time.strftime('%T'),flush=True)
    if full:
        out['cells']=[]
        for t in [0.,L/2]:
            A=boundary(z,values,y,t,-L)
            for x in [0.,L]:
                B=boundary(z,values,y,t,x)
                v=pair(A,B,arb(L),h)
                out['cells'].append(dict(intensity=tight(v[0]),bands=v[2],
                                         Jensen=[tight(r/arb(L)) for r in v[1]]))
                A=B
                print('t',t,'right',x,'result',out['cells'][-1],time.strftime('%T'),flush=True)
    return out
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--n',type=int,default=512)
    p.add_argument('--k',type=int,default=16)
    p.add_argument('--design',action='store_true')
    p.add_argument('--event',action='store_true')
    p.add_argument('--record',action='store_true')
    args=p.parse_args()
    n,k=args.n,args.k
    trial=OUT/f'peak_{n}_{k}.npy'
    file=OUT/f'peak_{n}_{k}.json'
    if args.design:np.save(trial,design(n,k))
    a=proof(n,k,np.load(trial),not args.event)
    print(a,flush=True)
    if args.record:
        with open(file,'w') as f:json.dump(a,f,indent=1)
    else:
        with open(file) as f:b=json.load(f)
        for k,v in a.items():check(b[k]==v)
        print('PASS',flush=True)

