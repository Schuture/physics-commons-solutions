"""Finite rational checks of C10 and of the S3/posterior interface.
Use a separate tail atom for C10. Use a finite law with tail sent to vacuum
as an arbitrary mask law for S3, which requires no optical hypothesis.
"""
from fractions import Fraction as F
from math import comb
from fock_markers import circuit, direct
import sympy as s
assert __debug__
m=4
Nmax=m*m//2
nmask=1<<m
D=lambda n,h:comb(n+h-1,n)
def diff(v,w):
    assert len(v)==len(w)
    return sum(abs(a-b) for a,b in zip(v,w))
def normalize(a,zero=0):
    z=sum(a)
    if z: return [x/z for x in a]
    return [F(i==zero) for i in range(len(a))]
def by_mask(v):
    assert len(v)==(Nmax+1)*nmask
    return [sum(v[i*(Nmax+1):(i+1)*(Nmax+1)]) for i in range(nmask)]
def trans(pi):
    # Compose the auxiliary proposal H with the reverse conditional sampling matrix.
    H=[[F(m if i==t else int((i^t).bit_count()==1),2*m) for t in range(nmask)] for i in range(nmask)]
    A=[normalize([pi[i]*H[i][t] for i in range(nmask)],t) for t in range(nmask)]
    return [[sum(H[i][t]*A[t][j] for t in range(nmask) if H[i][t]) for j in range(nmask)] for i in range(nmask)]
def act(pi,K): return [sum(a*b for a,b in zip(pi,r)) for r in zip(*K)]
def update(true,w):
    pt=by_mask(true)
    wt=by_mask(w)
    E=diff(true,w)
    e=diff(pt,wt)
    assert sum(pt)==1 and e<=E
    P=trans(pt)
    Q=trans(wt)
    assert all(sum(x)==1 for x in P+Q)
    assert act(pt,P)==pt
    assert all(pt[i]*P[i][j]==pt[j]*P[j][i] for i in range(nmask) for j in range(nmask))
    assert sum(p*diff(x,y) for p,x,y in zip(pt,P,Q))<=2*e
    out=act(pt,Q)
    assert diff(pt,out)<=2*e
    # Preceding measure restricted to even masks. Subprobability factor 1.
    a=[p if i%2==0 else F(0) for i,p in enumerate(pt)]
    assert diff(act(act(a,P),P),act(act(a,Q),Q))<=4*e
    def draw(v):
        law=[]
        for i,prob in enumerate(v):
            law.extend(prob*x for x in normalize(w[i*(Nmax+1):(i+1)*(Nmax+1)]))
        return law
    assert diff(draw(pt),true)<=2*E and diff(draw(out),true)<=2*(E+e)

def cap(p,b,w,R=32,M=4):
    # p and b include tail. w has mass zero there.
    assert sum(p)==sum(b)==1
    assert all(0<=x<=M*y for x,y in zip(w,b))
    Z=sum(w); e=diff(p,w)
    assert abs(1-Z)<=e
    if e<=F(1,2): assert 2*Z>=1
    if e<1: assert Z and M/Z<=M/(1-e)
    if Z: assert diff(p,normalize(w))<=2*e
    # Sum success masses for each possible stopping time.
    miss=1-Z/M
    factor=sum(miss**t for t in range(R))/M
    law=[factor*x for x in w]
    law[0]+=miss**R
    assert sum(law)==1
    if Z: assert factor==(1-miss**R)/Z
    assert diff(law,p)/2<=2*e+(1-F(1,2*M))**R
    return Z,e,diff(law,p)/2

def run(tag,U,k,v):
    q=F(v,1+v)
    vac=(1-q)**(k//2)
    a=(U[:,:k]*U[:,:k].T).applyfunc(s.expand_complex)
    f,bins=direct(a,Nmax,q,k)
    true=[]; b=[]; det=[]; deg2=[]
    for mask in range(nmask):
        h=mask.bit_count()
        sub=[x for x in range(nmask) if (x&mask)==x]
        for j in range(Nmax+1):
            n=2*j
            true.append(vac*f[mask][j])
            if not n or not h or h>n:
                x=true[-1]
                assert (not x) or (not n and not mask)
                b.append(x); det.append(x); deg2.append(x)
                continue
            mult=comb(n-1,h-1)
            b.append(vac*q**j*comb(k//2+j-1,j)*mult/D(n,m))
            z=sum(f[t][j] for t in sub)
            w=sum(bins[t][i][j] for t in sub for i in range(m))
            corr=F((h+1)*(h+2)*(h+3),(n+h)*(n-1)*(n+h+1))*(w-F(n*(n-1),h+1)*z)
            det.append(vac*z*mult/D(n,h))
            deg2.append(vac*(z-corr)*mult/D(n,h))
    tail=1-sum(true)
    assert tail>0 and tail==1-sum(b)
    assert min(det)>=0
    if k==2 and tag=='identity': assert min(deg2)<0
    pt=true[:]; pt[0]+=tail
    for name,r in [('det',det),('degree2',deg2),('empty',[F(0)]*len(b))]:
        w=[max(F(0),min(x,m*y)) for x,y in zip(r,b)]
        z,e,tv=cap(true+[tail],b+[tail],w+[F(0)])
        update(pt,[max(F(0),x) for x in r])
        if name!='empty':
            print(tag,k,v,name,*(format(float(x),'.9g') for x in (tail,z,e,tv)))
if __name__=='__main__':
    print('U k nu score tail Z e_U TV_R32 (rounded for display only)')
    for t,U in [('identity',s.eye(4)),('mix',circuit())]:
        for k,v in [(2,2),(4,1),(2,8)]:
            run(t,U,k,v)
    print('C10, S3 and posterior exact inequalities passed on 18 tables including 6 empty tables.')
