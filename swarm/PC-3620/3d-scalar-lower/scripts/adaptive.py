"""Search for a low range on a tuned orbit. Numerical heuristic only.
Usage: OPENBLAS_NUM_THREADS=1 python3 scripts/adaptive.py 96 24 .80 751
"""
from flat_search import *
import os
if os.environ.get("ORBIT_KERNEL"):
    from fast_orbit import Orbit
from scipy.optimize import linprog
from scipy.signal import find_peaks


def vertices(q,slope,dt):
    # cubic Hermite extrema, with periodic neighboring samples
    a=q
    b=slope*dt
    d=2*(a-np.roll(a,-1))+b+np.roll(b,-1)
    c=np.roll(a,-1)-a-b-d
    disc=np.maximum(0.,c*c-3*d*b)
    v=np.vstack([(-c-np.sqrt(disc)),(-c+np.sqrt(disc))])/(3*d)
    ii,j=np.where((v>=0)&(v<1)&(disc>0))
    t=v[ii,j]
    extremes=a[j]+t*(b[j]+t*(c[j]+t*d[j]))
    return (j+t)*dt,extremes,j


def improve(s,P,init,seed,total=14,weight=0.):
    n=s.n
    rt=np.sqrt(n)
    orb=Orbit(s,15)
    rng=np.random.default_rng(seed)
    t=np.linspace(0,P,int(np.ceil(P/.78)),endpoint=False)
    z=(t[:,None]*s.omega)%(2*pi)
    step=t[1]
    x=init.copy()
    pp=None
    q,D,pp=orb.batched(z+x,init=None,tol=4.e-7)
    cap=.3
    best=10.
    bestx=x.copy()
    width=q.max()-q.min()
    print(f'initial range {q.min():.8f}..{q.max():.8f} scaled half={.5*width*rt:.7f}',flush=True)
    for j in range(total):
        peaks,orders,ix=vertices(q,D@s.omega,step)
        top=(orders.max()+orders.min())/2
        selected=np.argsort(-abs(orders-top))[:max(5*n,100)]
        ids=ix[selected]
        st=peaks[selected]
        a=z[ids]+x+(st-t[ids])[:,None]*s.omega
        scores,der,ip=orb.batched(a,init=pp[ids],tol=2.e-6)
        # locate stationary phases by 2-3 Newton steps using secant curvature
        slope=der@s.omega
        delta=(D[(ids+1)%len(t)]@s.omega-D[ids]@s.omega)/step
        for k in range(2):
            shift=np.clip(-slope/(delta+1.e-11),-.2,.2)
            a=a+shift[:,None]*s.omega
            prevslope=slope
            scores,der,ip=orb.batched(a,init=ip,tol=5.e-7)
            slope=der@s.omega
            mask=abs(shift)>1.e-6
            delta[mask]=(slope[mask]-prevslope[mask])/shift[mask]
        cur=(1+weight)*scores.max()-(1-weight)*scores.min()
        if cur<best+1.e-8:
            cap=min(.35,cap*1.2)
            best=cur
            bestx=x.copy()
        else:
            cap=cap*.53
            if cur>best*1.03:
                x=bestx.copy()
                q,D,pp=orb.batched(z+x,init=pp,tol=4.e-7)
                continue
        print(f'  iteration {j:2d} cap {cap:.6g} range {scores.min():.8f}..{scores.max():.8f} scaled half={.5*cur*rt:.7f} best={.5*best*rt:.7f}',flush=True)
        obj=np.r_[np.zeros(n),1.+weight,1.-weight]
        bds=[(-cap,cap)]*n+[(None,None)]*2
        matrix=np.vstack([np.column_stack([sig*der,-np.ones(len(scores))*(sig>0),-np.ones(len(scores))*(sig<0)]) for sig in (1.,-1.)])
        y=linprog(obj,matrix,np.r_[-scores,scores],bounds=bds,method='highs-ds',options={'threads':1})
        if not y.success:raise RuntimeError(y.message)
        x+=.75*y.x[:n]
        if cap<.001:break
        q,D,pp=orb.batched(z+x,init=pp,tol=4.e-7)
    return bestx


def main(n,c,r,seed,total,weight=0.,prior=None):
    P=c*n
    s,k,err=integrate(*grid(n,r),P,steps=3,quad=36)
    for _ in range(2):
        d=s.right(k*2*pi/P-s.omega)
        s=Spectrum(s.a+d[:n],s.b+d[n:],48)
    print(f'n={n} c={c} r={r} P={P} period err={max(abs(s.omega*P-2*pi*k)):.5g}',flush=True)
    low,high=limits(s)
    print(f'gap [{low:.9g},{high:.9g}] normalized width={n*(high-low):.6g}',flush=True)
    init=np.random.default_rng(seed).random(n)*2*pi
    if prior:
        with open(prior) as f:
            init=np.array([float(v) for v in next(t for t in f if t.startswith("alpha ")).split()[1:]])
        assert len(init)==n
    if weight!=0.:
        print(f'Iterations report the weighted objective (1+d)*max-(1-d)*min with d={weight}')
    x=improve(s,P,init,seed,total=total,weight=weight)
    print('alpha',' '.join(f'{u:.15g}' for u in x),flush=True)
    orb=Orbit(s,22)
    TT=np.linspace(0,P,int(np.ceil(P/.25)),endpoint=False)
    q,D,_=orb.batched((TT[:,None]*s.omega)%(2*pi)+x,tol=1.e-8)
    st,q1,_=vertices(q,D@s.omega,TT[1])
    a0,b0=min(q1),max(q1)
    shift=(b0+a0)/2
    lam=(low+high)/2-3*shift
    delta=1.5*(b0-a0)/lam
    print(f'fine range={a0:.9g}..{b0:.9g} scaled half={(b0-a0)*np.sqrt(n)/2:.7g} delta needed~{delta:.7g} lambda~{lam:.8g} formula width~{(high-low)/(1+delta)/lam:.6g}')


if __name__=='__main__':
    main(int(sys.argv[1]),float(sys.argv[2]),float(sys.argv[3]),int(sys.argv[4]),
         int(sys.argv[5]) if len(sys.argv)>5 else 14,
         float(sys.argv[6]) if len(sys.argv)>6 else 0.,
         sys.argv[7] if len(sys.argv)>7 else None)
