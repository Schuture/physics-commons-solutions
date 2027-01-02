"""All masks of a fixed rational unitary. Certify TV against the D.3
determinant diagnostic using integer arithmetic. At the end, check the
floating calculation against this enclosure. This is not a Haar draw.
"""
from fractions import Fraction as F
from math import isqrt,comb
import sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from click_experiment import constants,sample
assert __debug__
S=1<<128

def make(m,k):
    # U = H(v) H(w) diag(i^j),  j=0,...,m-1. H is the orthogonal reflection.
    H=np.eye(m,dtype=object)
    T=1
    for seq in (list(range(1,m+1)),[(-1)**i for i in range(m)]):
        d=sum(x*x for x in seq)
        v=np.array(seq,dtype=object)
        H=H@(d*np.eye(m,dtype=object)-2*np.outer(v,v))
        T*=d
    assert np.array_equal(H.T@H,T*T*np.eye(m,dtype=object))
    B=(H[:,:k]*np.array([(-1)**i for i in range(k)],dtype=object))@H[:,:k].T
    U=H.astype(complex)/T*np.array([1j**i for i in range(m)])
    return B,T*T,U

def poly(B):
    # ascending integer coefficients of det(1-4z B^T B) by Newton's identities
    h=len(B)
    a=4*(B.T@B)
    t=a
    c=[1]
    p=[]
    for j in range(1,h+1):
        p.append(int(np.trace(t)))
        x,r=divmod(-sum(w*z for w,z in zip(reversed(c),p)),j)
        assert r==0
        c.append(x)
        if j<h:t=t@a
    return c

def invert(x,m):
    x=x.copy()
    for j in range(m):
        d=1<<j
        for block in range(0,len(x),2*d):
            for i in range(block,block+d):
                x[i+d]-=x[i]
    return x

def decimal_ball(y,r):
    # outward decimal endpoints with 18 fractional digits
    def endpoint(q,up):
        a=q.numerator*10**18
        x= -((-a)//q.denominator) if up else a//q.denominator
        assert x>=0
        return '%d.%018d'%divmod(x,10**18)
    assert r<F(1,10**24)
    return '[%s, %s]'%(endpoint(y-r,False),endpoint(y+r,True))

def run(args):
    m,k,v=args
    assert m%2==0 and v in (1,2)
    B,L,U=make(m,k)
    d=4*L*L*(1+v)//v
    assert d*v==4*L*L*(1+v)
    vacden=(1+v)**k
    vs=isqrt(S*S//vacden)  # floor S times vacuum
    lo=2*sum(F(1,(2*i+1)*3**(2*i+1)) for i in range(20))
    hi=lo+F(9,4*41*3**41)
    R=int(38*m*lo)-1
    assert R==int(38*m*hi)-1
    n=m*m//2; w=1<<m
    exactmask=[]
    pol=[]
    size=[mask.bit_count() for mask in range(w)]
    for mask,h in enumerate(size):
        ids=[j for j in range(m) if mask>>j&1]
        c=poly(B[np.ix_(ids,ids)])
        pol.append(c)
        q=0
        for x in c:q=q*d+x
        # q=d^h P(1/d). Probability^2=d^h/(vacden*q)
        assert q>0
        exactmask.append(isqrt((S*S*d**h)//(vacden*q)))
    exactmask=invert(exactmask,m)
    assert min(exactmask)>=-(1<<m) and sum(exactmask)==S
    # g_l indexed by l modulo m+1. Compute exact counts, round only the final weights.
    gs=[[1]*w]+[[0]*w for j in range(m)]
    a=[vs]+[0]*(w-1); p=a.copy()
    am=a.copy()
    D=1
    gfull=1
    for t in range(1,n+1):
        D*=d
        gfull,rem=divmod(gfull*(k+2*t-2)*2*L**2,t)
        assert rem==0
        u=gs[t%(m+1)]
        old=[gs[(t-i)%(m+1)] for i in range(1,min(m,t)+1)]
        for mask,c in enumerate(pol):
            r=-sum((2*t-i)*x*y[mask] for i,(x,y) in enumerate(zip(c[1:],old),1))
            u[mask],rem=divmod(r,2*t)
            assert rem==0 and u[mask]>=0
        assert u[-1]==gfull
        z=invert(u,m)
        assert min(z)>=0 and sum(z)==gfull
        den=[comb(h+2*t-1,2*t) for h in range(m+1)]
        wpos=[0]+[comb(2*t-1,h-1) for h in range(1,m+1)]
        cuts=[0]+[vs*m*gfull*wpos[h]//(den[m]*D) for h in range(1,m+1)]
        for mask,h in enumerate(size):
            y=0
            if wpos[h]:y=min(cuts[h],vs*u[mask]*wpos[h]//(D*den[h]))
            a.append(y); am[mask]+=y
            p.append(vs*z[mask]//D)
    A=sum(a)
    assert 0<A<=m*S and sum(p)<=S and sum(am)==A
    t_out=S*(m*S-A)**R//((m*S)**R)
    def numerator(i,x):
        return (S-t_out)*x+(t_out*A if i==0 else 0)
    # Joint via overlap (tail does not participate). All-count masks via l1.
    joint=1-F(sum(min(numerator(i,x),y*A) for i,(x,y) in enumerate(zip(a,p))),A*S)
    masktv=F(sum(abs(numerator(i,x)-y*A) for i,(x,y) in enumerate(zip(am,exactmask))),2*A*S)
    # No more than mx grid units of rounding per entire table, since sum f<=m
    # under the reference and 1/vacuum<=ceil(sqrt(vacden)).
    mx=len(a)+m*(isqrt(vacden)+1)
    qerr=F(mx,A)+F(1,S)+F(R*mx,m*S)
    rj=qerr+F(mx,S)
    rm=qerr+F(3**m,2*S)
    certified=(decimal_ball(joint,rj),decimal_ball(masktv,rm))
    # Floating comparison is separate from the integer enclosure.
    C=constants(m,k,v)
    assert (n,R)==(C[5],C[-1])
    est=sample(C,None,1,U[None,:,:])
    err=[abs(float(x)-est['det_'+name+'_TV'][0]) for name,x in [('joint',joint),('mask',masktv)]]
    assert max(err)<5.e-10
    return 'm=%d k=%d nu=%d R=%d\njoint %s\nmask  %s\nabsolute floating differences %.4g %.4g'%(m,k,v,R,*certified,*err)

if __name__=='__main__':
    m=int(sys.argv[1]) if len(sys.argv)>1 else 14
    with ProcessPoolExecutor(max_workers=3) as pool:
        for output in pool.map(run,[(m,m,1),(m,m//2,2),(m,m,2)]):
            print(output,flush=True)
