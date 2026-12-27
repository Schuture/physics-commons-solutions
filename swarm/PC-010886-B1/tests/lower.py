"""Exact scalar checks, small geometric enumeration, and floating point tests for slower.md."""
from fractions import Fraction as F
from itertools import combinations,product
from math import sqrt,exp,sinh,isclose
from random import Random

def constants():
    # All numbers used in the estimates below are decimal rationals.
    a=F(9,20)
    p=2-3*a
    q=F(1,10**116)
    eps=F(1,10**26)
    tau=F(1,10**32)
    tiny=F(1,10**36)
    rho=F(1,10**6)
    T=10**12
    lam=F(1,200)
    delta=F(1,10**5)
    assert tau<eps/2/2/256 and tiny*4<eps/2/2/128
    # W perturbation
    assert 2*rho*(4/2+2*F(9,4))<20*rho
    assert (20*36+8*180)*rho<F(1,100)
    assert 4*rho+8*rho+(4*rho)**2<20*rho
    # Completing squares for the three-element products
    for w,B in [(F(1,4),F(75,1000)),(F(1,2),-F(131,100))]:
        b=(F(9,4)-(2+(p+4*rho)/(1-2*a))*w)
        assert (p-4*rho if b>=0 else p+4*rho)*b-20*rho*w>B
    assert 8**20*32**9*32000**7<1600**20
    assert F(99,100)-F(131,100)*delta*1600*36>F(1,5)
    assert F(1,5*900)>F(1,10000)
    # Boundary and shape conditions
    assert (15/(lam*delta))**20 * eps**7 < 1
    assert (lam*delta/15)**40>F(2,10**39)**9
    assert lam*rho/4>4/T
    # tetrahedron and RP
    assert 24*(1+q)**2*(1+F(10**18,10**24)) < 25
    assert 2*4*F(64,100)**2*25<100
    assert F(1,100)/(1+4*delta)/(1+rho)>lam
    assert 768*128**5*15*256**3<(9*10**10)**2
    assert (10**11)**2*q < (lam*F(1,10000)*F(1,2*10**39))**2
    assert q/4/(T+100)>F(1,10**130)
    print("rational checks passed for shell window, tetrahedron, barrier, RP and contraction")

def sub(x,y):return tuple(a-b for a,b in zip(x,y))
def add(x,y):return tuple(a+b for a,b in zip(x,y))
def mul(x,s):return tuple(a*s for a in x)
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def n2(x):return dot(x,x)
def norm(x):return sqrt(n2(x))
normals=[z for z in product(range(-1,2),repeat=3) if 0<n2(z)<=2]

def gaps(P):
    good=set()
    ds=[min(n2(sub(x,y)) for j,y in enumerate(P) if i!=j) for i,x in enumerate(P)]
    for v in normals:
        h=sorted([(dot(x,v),i) for i,x in enumerate(P)])
        if (h[-1][0]-h[-2][0])**2*64**2>=ds[h[-1][1]]*n2(v):
            good.add(h[-1][1])
    return good

def discrete():
    n=0
    sizes=[0]*5
    for P in combinations(list(product(range(-1,2),repeat=3)),4):
        g=gaps(P)
        sizes[len(g)]+=1
        assert len(g)>=2
        n+=1
    print("lattice quartets",n,"numbers by count of exposed eligible indices",sizes)

def phi(X,detail=False):
    y=[sub(x,tuple(sum(v)/4 for v in zip(*X))) for x in X]
    s=sqrt(sum(n2(t) for t in y))
    r=[[norm(sub(x,t)) for t in X] for x in X]
    m=min(r[i][j] for i,j in combinations(range(4),2))
    psi=1.
    for i,j in combinations(range(4),2):psi*=r[i][j]**(-1/3)
    a,p=.45,.65
    z=1.e-6
    W=1+z*(s-1)**2
    theta=0.
    for i,j,k in combinations(range(4),3):
        theta+=(r[i][j]*r[j][k]*r[i][k])**(-a)*s**-p
    B=W*(psi+1.e-5*theta)
    if not detail:return B
    U=min(2/(r[0][i]*r[j][k]) for i,j,k in ((1,2,3),(2,1,3),(3,1,2)))
    def curv(i):
        w=n2(y[i])/s**2
        d=min(x for x in r[i] if x>0)
        v={j:mul(sub(X[i],X[j]),1/r[i][j]**2) for j in range(4) if j!=i}
        A=sum(n2(sub(v[j],v[k])) for j,k in combinations(v,2))/9
        assert A*s**2>=1/36-1.e-12 and A*d*d>=1/900-1.e-12
        def curv_piece(b,ex,idx):
            ell=ex-2*z*s*(s-1)/W
            dl=-2*z*s*(2*s-1)/W+(ex-ell)**2
            t=(0.,0.,0.)
            h=0.
            for j in idx:
                t=add(t,v[j])
                h+=n2(v[j])
            return b*h-b*b*n2(t)+(ell*(2.25-(2+ell)*w-2*b*dot(y[i],t))+dl*w)/s**2
        D=curv_piece(1/3,0,v)*psi
        for jj in combinations(range(4),3):
            j,k,l=jj
            term=(r[j][k]*r[j][l]*r[k][l])**(-a)*s**-p
            D+=1.e-5*term*curv_piece(a,p,[j for j in jj if i!=j] if i in jj else [])
        return D*W,d
    return B,s,m,psi,U,curv,y

def sample():
    rng=Random(12345)
    def pt():return tuple(rng.uniform(-1,1) for _ in range(3))
    mn=1.e20
    worst=0.
    n=nc=nfd=0
    for j in range(3000):
        x=pt()
        X=[x,pt(),pt(),pt()]
        if j%4==0:
            X[1]=add(x,mul(pt(),10**rng.uniform(-12,-2)))
        if j%4==1:
            X[1]=add(x,mul(pt(),10**rng.uniform(-12,-2)))
            X[2]=add(x,mul(pt(),10**rng.uniform(-9,-2)))
        if j%4==2:
            X=[(rng.uniform(-1,1),0.,0.) for _ in range(4)]
        sz=phi(X,True)[1]
        size=rng.uniform(.5,2)
        X=[mul(t,size/sz) for t in X]
        B,s,m,P,U,C,y=phi(X,True)
        g=gaps(X)
        assert len(g)>=2
        if U<.005*B:continue
        nc+=1
        assert m>=1.e-26*s
        for i in range(4):
            if n2(y[i])>.5*s**2:continue
            n+=1
            D,d=C(i)
            assert D>1.e-4*P/d**2
            assert m*d*P>5.e-40
            mn=min(mn,D*d**2/P)
            if d>.08 and j%4==3:
                h=d*3.e-4
                Dfd=6*B
                for k,t in product(range(3),(-h,h)):
                    Y=X.copy()
                    Y[i]=add(X[i],tuple(t if l==k else 0. for l in range(3)))
                    Dfd-=phi(Y)
                Dfd/=h*h
                worst=max(worst,abs(Dfd-D)/D)
                assert isclose(Dfd,D,rel_tol=.0001)
                nfd+=1
    print("random and near-collision quartets passing contact",nc,"eligible curvatures",n)
    print("smallest sampled negative Laplacian in units Psi/d_i^2",format(mn,'.6g'))
    print("finite difference checks",nfd,"worst relative error",format(worst,'.2g'))

def rp():
    # exact kernel derivative on a mixture of Yukawa kernels
    for s in (.01,.3,1.,4.,100.):
        for a in (.01,1.,10.):
            # Use expm1 to avoid loss
            from math import expm1
            d=exp(-a*s/2)*(-expm1(-a*s/2))
            assert a**4*exp(-a*s)*s**4<=384*d
    print("Yukawa fourth derivative test passed")
if __name__=='__main__':
    constants()
    discrete()
    sample()
    rp()

