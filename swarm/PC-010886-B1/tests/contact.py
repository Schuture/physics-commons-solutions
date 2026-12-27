"""Numerical geometry, Laplacian, and moment checks for sharper.md."""
from math import prod,log,exp,cos,sin,pi,sqrt,isclose
from random import Random
from itertools import product,combinations
from collections import Counter
from lower import add,sub,dot,mul,n2,norm,normals
rho=1.e-6
c=.0015
N=[mul(x,1/norm(x)) for x in normals]
def barrier(X,more=False):
    r=[[norm(sub(x,y)) for y in X] for x in X]
    y=[sub(x,tuple(sum(v)/4 for v in zip(*X))) for x in X]
    s=sqrt(sum(map(n2,y)))
    D=max(map(max,r))
    psi=prod(r[i][j] for i,j in combinations(range(4),2))**(-1/3)
    u=[max(r[j][k] for j,k in combinations(set(range(4))-{i},2)) for i in range(4)]
    P=[prod(t for t in p if t>0)**(1/3) for p in r]
    W=1+rho*(s-1)**2
    w=[max(0,log(a/(3*b))) for a,b in zip(P,u)]
    g=[(1-exp(-z)) for z in w]
    R=1+c*sum(z-t-t*t/2 for z,t in zip(w,g))
    B=W*psi*R
    if not more:return B
    M=max(r[0][i]*r[j][k] for i,j,k in [(1,2,3),(2,3,1),(3,1,2)])
    assert sum(t>0 for t in w)<=1
    def curvature(i):
        v=[mul(sub(X[i],x),1/d**2) for x,d in zip(X,r[i]) if d>0]
        grad=mul(add(v[0],add(v[1],v[2])),1/3)
        A=sum(n2(sub(a,b)) for a,b in combinations(v,2))/9
        a=R-c*g[i]**2
        curv=a*A+c*g[i]*(1-3*exp(-w[i]))*n2(grad)
        L=2*rho*(n2(y[i])/s**2+(s-1)*(2.25-n2(y[i])/s**2)/s)
        C=4*rho*(s-1)*a*dot(y[i],grad)/s
        return psi*(W*curv-R*L+C)
    return r,u,s,D,M,w,B,curvature

def verify(X,fd=False):
    r,u,s,D,M,w,B,L=barrier(X,True)
    if M*B>.999**(-2)/.081:return 'outside',1.e8,0.
    top=[]
    for n in N:
        h=sorted((dot(x,n),i) for i,x in enumerate(X))
        top.append((h[-1][0]-h[-2][0],h[-1][1],n))
    h,i,n=max(top)
    assert h+1.e-10>sqrt(2/3)*D-u[i]
    if h>=D/6:
        a,b,k=sorted(set(range(4))-{i})
        ell=max((a,b,k),key=lambda j:min(r[j][l] for l in (a,b,k) if j!=l))
        G=h
        U=min(2*h/3,u[i]/2)
        if h<=.18*D:
            assert min(t for t in r[i] if t>0)<=.86*D+1.e-12
        kind='active' if w[i]>0 else 'inactive'
    else:
        kind='two pairs'
        # x-axis of largest range
        a=max(range(3),key=lambda j:max(z[j] for z in X)-min(z[j] for z in X))
        order=sorted(range(4),key=lambda j:X[j][a])
        left,right=order[:2],order[2:]
        if r[left[0]][left[1]]>r[right[0]][right[1]]:
            left,right=right,left
        t=r[right[0]][right[1]]
        assert t<=sqrt(5)*h+1.e-10
        assert t/D>.22**3
        sep=sub(add(X[right[0]],X[right[1]]),add(X[left[0]],X[left[1]]))
        delta=sub(X[right[0]],X[right[1]])
        e=[int(k==a)*(1 if sep[a]>=0 else -1) for k in range(3)]
        if abs(delta[a])<.28*t:
            b=max(set(range(3))-{a},key=lambda j:abs(delta[j]))
            e[b]=1 if sep[b]>=0 else -1
        n=mul(e,1/norm(e))
        ell,i=sorted(right,key=lambda j:dot(n,X[j]))
        G=.28*t
        U=.17*D
    assert not any(w[k]>0 and k!=i for k in range(4))
    j,k=set(range(4))-{i,ell}
    assert dot(sub(X[i],X[ell]),n)>G-1.e-12
    for a in (j,k):
        assert dot(sub(X[i],X[a]),n)>G-1.e-12
        assert 2*(dot(sub(X[i],X[a]),n)-2*G/3)>U-1.e-12
        assert r[ell][a]>U-1.e-12
    result=L(i)*G**3*U
    assert result>.000095
    err=0.
    if fd:
        step=min(t for t in r[i] if t>0)*.0007
        out=6*B
        for b,z in product(range(3),(-step,step)):
            Y=list(X)
            Y[i]=add(X[i],tuple(z if q==b else 0 for q in range(3)))
            out-=barrier(Y)
        err=abs(out/step**2-L(i))/L(i)
        assert err<.002,(X,i,B,L(i),out/step**2,err)
    return kind,result,err

def run():
    counts=Counter()
    bounds={}
    maxerr=0
    def record(X,fd=False):
        nonlocal maxerr
        size=barrier(X,True)[2]
        Y=[mul(x,1.2/size) for x in X]
        kind,val,err=verify(Y,fd)
        counts[kind]+=1
        bounds[kind]=min(bounds.get(kind,1.e6),val)
        maxerr=max(err,maxerr)
    for X in combinations(product(range(-1,2),repeat=3),4):
        record(X)
    print('lattice quartet cases',dict(counts))
    random=Random(6843)
    def point():
        v=tuple(random.normalvariate(0,1) for _ in range(3))
        return mul(v,1/norm(v))
    for i in range(6000):
        X=[point() for _ in range(4)]
        if i%3==0:
            scale=10**random.uniform(-5,-.3)
            X[1],X[2]=mul(X[1],scale),mul(X[2],scale)
            X[0]=(0.,0.,0.)
        if i%3==1:
            scale=10**random.uniform(-2,-.3)
            X[1]=add(X[0],mul(X[1],scale))
            X[3]=add(X[2],mul(X[3],scale))
        record(X,True)
    print('including random and near-collision cases',dict(counts))
    print('sampled lower values', {k:format(x,'.6g') for k,x in bounds.items() if k!='outside'})
    print('worst finite-difference relative error',format(maxerr,'.6g'))
def moments():
    # Midpoint quadrature on polar angles. The chart volume is (2/pi) sin^2(theta) dtheta.
    n=20000
    v=0.
    a=sqrt(3/8)
    for i in range(n):
        t=pi*(i+.5)/n
        v+=2*sin(t)**2/(4*sin(t/2)**2*n)
    assert isclose(v,1.,rel_tol=2.e-13)
    print('chord average',format(v,'.13f'),'quadratic-weight energy',format(4*a*a*v,'.13f'))
    n=10000
    for b in [.001,.2,1,12]:
        T=2.
        A=0.
        for j in range(n):
            t=(j+.5)*T/n
            A+=(b*exp(t))**4*exp(-b*exp(t))*T/n
        assert 0<A<=6.01*(exp(-b*1.e-4)-exp(-b*exp(T)))
    print('averaged Yukawa fourth derivatives passed')
if __name__=='__main__':
    run()
    moments()
