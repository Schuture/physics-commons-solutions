"""Numerical tests of the two-layer comparison and marked-cluster volume estimates."""
from itertools import product
from functools import cache
import numpy as np
from math import exp,log,sqrt

def sets(S):
    P=S
    while True:
        yield P
        if not P:return
        P=(P-1)&S

def run(n,edge):
    bits=tuple(1<<i for i in range(n))
    V=(1<<n)-1
    K=np.zeros((n,n))
    for i,j in edge:K[i,j]=K[j,i]=.17+.12*((3*i+5*j+1)%5)
    @cache
    def data(S):
        ids=[i for i,b in enumerate(bits) if b&S]
        u=np.zeros((1<<len(ids),n))
        if ids:u[:,ids]=list(product([-1,1], repeat=len(ids)))
        w=np.exp((u@K*u).sum(1)/2)
        return w.mean(),(u.T*w)@u/w.sum(),u,w/w.sum()
    def Z(S):return data(S)[0]
    def G(S):return data(S)[1]
    @cache
    def con(S,a,b,k):
        return G(S)[a,b]*Z(S)**k-sum(con(U,a,b,k)*Z(S^U)**k for U in sets(S)
                                      if U!=S and bits[a]&U and bits[b]&U)
    def weight(S,a,b,k):
        return [(U,con(U,a,b,k)*(Z(S^U)/Z(S))**k)
                for U in sets(S) if bits[a]&U and bits[b]&U]
    @cache
    def inner(U,T,mix):
        return Z(U)*Z((U^T) if mix else U)-sum(inner(B,T,mix)*Z(U^B)**2
                         for B in sets(U) if B&T==T and B!=U)
    @cache
    def law(T,mix):
        vals=[(U,inner(U,T,mix)*Z(V^U)**2/(Z(V)*Z(V^T if mix else V)))
              for U in sets(V) if U&T==T]
        assert min(w for U,w in vals)>-1e-10 and abs(sum(w for U,w in vals)-1)<1e-10
        return vals
    mat=G(V)
    def close(x,y):assert np.max(np.abs(x-y))<2e-9
    def le(x,y):assert np.max(x-y)<2e-9
    def mass(S,p):return sum(p[i] for i in range(n) if S&bits[i])
    for T in sets(V):
        A,B=[sum(w*(mat-G(V^C)) for C,w in law(T,k)) for k in (False,True)]
        assert np.linalg.eigvalsh(A).min()>-1e-10
        le(B,A)
        le(np.diag(A),2*np.diag(B))
        for i,j in product(range(n),repeat=2):
            close(A[i,j],sum(w for S,w in weight(V,i,j,2) if S&T))
    for a,b in product(range(n),repeat=2):
        # Reverse order of the single and full exterior components.
        direct=dict(weight(V,a,b,2))
        comp={S:0. for S in direct}
        for T,w in weight(V,a,b,1):
            for S,v in law(T,True):comp[S]+=w*v
        for S,w in direct.items():close(comp[S],w)
    boundratios=[]
    for j in range(3):
        p=np.array([.1+.2*((3*i+4*j)%5) for i in range(n)])
        if j==2:p[0]=0
        B=np.sqrt(p)[:,None]*mat*np.sqrt(p)[None,:]
        rho=.1+j*.05
        p*=rho/np.linalg.eigvalsh(B).max()
        P=np.diag(p)
        def layer(A,B):
            u,w=data(A)[2:]
            v,y=data(B)[2:]
            joint=np.exp(u@P@v.T)*w[:,None]*y[None,:]
            z=joint.sum()
            return z,(u.T*joint.sum(1))@u/z,u.T@joint@v/z
        @cache
        def tilt(A):return layer(A,A)[0]
        S=P@mat@P
        L=S@np.linalg.inv(np.eye(n)-mat@S)
        res=mat@np.linalg.inv(np.eye(n)-P@mat)
        row=layer(V,V)[1]+layer(V,V)[2]
        le(row,res)
        for A in sets(V):
            for B in [A,V]:
                # Replace layer B by a Gaussian.
                M=P@G(B)@P
                _,_,u,w=data(A)
                y=w*np.exp(.5*(u@M*u).sum(1))
                eff=(u.T*y)@u/y.sum()
                le(layer(A,B)[1],eff)
                # Probe supermodularity of the log of the replacement weight.
                v,h=data(B)[2:]
                a=.5*(u@M*u).sum(1)-np.log(np.exp(u@P@v.T)@h)
                d={tuple(x):z for x,z in zip(u,a)}
                for x in u:
                    for i,k in product(range(n),repeat=2):
                        if i>=k or x[i]!=-1 or x[k]!=-1:continue
                        y=x.copy();z=x.copy()
                        y[i]=z[k]=1
                        le(d[tuple(y)]+d[tuple(z)],d[tuple(x)]+d[tuple(np.maximum(y,z))])
            le(log(tilt(V)/tilt(A)),np.sum((mat-G(A))*L))
        for a,b in product(range(n),repeat=2):
            D=weight(V,a,b,2)
            close(row[a,b],sum(w*exp(mass(C,p))*tilt(V^C)/tilt(V) for C,w in D))
            val=0
            for T,w in weight(V,a,b,1):
                l=law(T,True)
                s=sum(v*mass(C,p) for C,v in l)
                cost=sum(v*log(tilt(V)/tilt(V^C)) for C,v in l)
                le(cost,2*rho/(1-rho**2)*s)
                val+=w*exp((1-2*rho/(1-rho**2))*s)
            le(val,row[a,b])
        # The estimate with the fourth trace and smeared marks.
        y=np.arange(n)+1.
        m=y@mat@y
        B=np.sqrt(p)[:,None]*mat*np.sqrt(p)[None,:]
        c=np.linalg.eigvalsh(B)
        assert c[-1]<=.200001
        # centered deletion exponential with multiplier 1
        q=sum(y[a]*y[b]*w*exp(np.sum(L*(mat-G(V^C))))
              for a,b in product(range(n),repeat=2) for C,w in weight(V,a,b,2))
        r=sum(y[a]*y[b]*w*exp(.5*mass(C,p))
              for a,b in product(range(n),repeat=2) for C,w in weight(V,a,b,2))
        le(r*r,q*(y@row@y))
        f=np.sum((c**2/(1-c**2))**2)
        boundratios.append([rho,q/m,r/m,f])
    print('sites',n,'all',1<<n,'sets, mark pairs',n*n,
          'two-layer, Gaussian, full and mixed hits, tilt and Jensen PASS')
    for row in boundratios:print(' rho, exp(trace cost), exp(volume/2), fourth trace bound scale',
                                 *(round(u,8) for u in row))

run(4,[(0,1),(1,2),(2,3),(3,0),(1,3)])
run(6,[(0,1),(2,3),(4,5),(0,2),(1,3),(2,4),(3,5)])

