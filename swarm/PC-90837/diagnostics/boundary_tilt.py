"""One-boundary jump interpolation and bond-field domination.
Uses full neutral levels in small chains and a scalar test for small wave numbers."""
from math import pi,cos,sin,sqrt,log
import numpy as np
from scipy.linalg import eigh,expm,eigvalsh
from scipy.special import comb
from uv_checks import heisenberg
from triplet_checks import low

def run(b,n):
    r=np.arange((b+1)**n)[:,None]//(b+1)**np.arange(n)%(b+1)
    I=np.flatnonzero(r.sum(1)==b*n//2);r=r[I]
    h=heisenberg(b/2,n).tocsr()[I,:][:,I].real.toarray()
    d=(-1.)**r[:,::2].sum(1);h*=d[:,None]*d
    E,V=eigh(h,subset_by_index=[0,0]);y=V[:,0]*np.sign(V[0,0])
    H=h-np.eye(len(r))*E[0]
    a=np.sqrt(np.prod(comb(b,r),axis=1));a/=a@y
    assert abs(a@y-1)<1.e-9
    bdot=np.min(a)
    assert np.linalg.norm(a)<=2**(b*n/2)
    t=.73;power=2.07
    dual=power/(power-1)
    for k in range(1,n//2):
        q=2*pi*k/n
        f=np.cos(q*np.arange(n))
        z=(b/2-r)@f
        v=np.cos(q*(np.arange(n)+.5))/(2*cos(q/2))
        assert np.max(abs(v+np.roll(v,1)-f))<1.e-12
        val=log((a*y)@np.exp(z))
        assert val>=((a*y)@(z*z))/3-1.e-9
        m=9
        D=expm(-t/m*H)
        # sample time at m left endpoints, exact discrete Holder and gauge.
        # boundary a at coordinate zero and y at the end
        W=a.copy()
        U=a.copy()
        cost=0.
        for j in range(m):
            W=(W*np.exp(dual*z/m))@D
            slope=power*(m-j-1)/m
            L=np.exp(slope*(z[:,None]-z[None,:]))
            K=.5*(H*L+H*L.T)
            loc=b/2*(b/2+1)*np.sum(np.cosh(slope*(f-np.roll(f,1)))-1)
            assert eigvalsh(K,subset_by_index=(0,0))[0]>=-loc-1.e-8
            cost+=t/m*loc
            U=U@(D*L)
        w=log(W@y)/dual;u=log(U@y)/power
        assert val<=w+u+1.e-9
        assert u<=(cost+b*n/2*log(2))/power+1.e-8
        # field in a continuous interval
        val2=log(a@expm(-t*H+dual*np.diag(z))@y)/dual
        assert val2<=dual*(v@v)/(2*t)+1.e-8
        print("b,n,k",b,n,k,"logZ, discrete weights, field/slack, jump slack",val,w,u,val2,dual*(v@v)/(2*t)-val2,(cost+b*n/2*log(2))/power-u)
    # normalized overlap with the first triplet in the z-oriented Neel frame
    def norm(l):
        E,p,r,i,w=low(b,n,l)
        return np.sqrt(p**2 @ np.prod(comb(b,r),axis=1))
    c=b*n/2*norm(0)/(np.sqrt(2)*norm(1))
    print("triplet ratio, square",c,c*c)

def tiny():
    for delta in np.geomspace(1.e-8,.25,57):
        for b in [1,2,7,1000]:
            t=delta**(-2/3)/b
            power=delta**(-2/3)
            dual=power/(power-1)
            a=dual/(16*(1-delta**2/4)*t)
            x=power*delta
            c=.5*t*b/2*(b/2+1)*.6*x*x/power
            d=b*log(2)/(2*power)
            assert .6*x*x>=np.cosh(x)-1
            assert (a+c+d)/b<=.8*delta**(2/3)
            assert 24*(a+c+d)/b<=20*delta**(2/3)
    print("scalar bounds verified")
if __name__=="__main__":
    tiny()
    for b,n in [(1,6),(1,8),(1,10),(2,4),(2,6),(3,4),(4,4)]:
        run(b,n)
    for b,n in [(1,18),(2,10),(2,12),(3,6),(4,6),(6,6)]:
        def norm(l):
            E,p,r,i,w=low(b,n,l)
            return np.sqrt(p**2 @ np.prod(comb(b,r),axis=1))
        c=b*n/2*norm(0)/(np.sqrt(2)*norm(1))
        print("triplet",b,n,c,c*c)

