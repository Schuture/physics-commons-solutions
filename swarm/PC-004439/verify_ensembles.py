#!/usr/bin/env python3
"""Finite checks on conditioned disorder, field-selection and polar estimates."""
import os
for name in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[name]="1"
from itertools import product,combinations
from math import pi,exp,log
import numpy as np
from numpy.linalg import norm
from scipy.linalg import polar
from verify_hierarchy import eigen,unitary,bare,configs,kick,X,Z,tensor,gap
seed=443935
rng=np.random.default_rng(seed)
def hard_constraints():
    # Two rare letters, redundant and nonredundant interval prohibitions
    n=5
    eps=.004
    sigma=np.array(list(product(range(3),repeat=n)),dtype=int)
    prob=np.array([1-2*eps,eps,eps])
    p0=np.prod(prob[sigma],axis=1)
    data=[]
    for l in range(n):
        for r in range(l+1,n+1):
            if l==0 and r==1: c=[2]
            elif r==l+1: continue
            else: c=[1]+[1+(i%2) for i in range(r-l-2)]+[2]
            event=np.all(sigma[:,l:r]==np.array(c),axis=1)
            data.append((l,r,event,(.05)**(r-l),np.array(c)))
    worst=np.zeros(11)
    for i,(l,r,e,x,_) in enumerate(data):
        den=x*np.prod([1-y for j,(a,b,g,y,_) in enumerate(data) if l<b and a<r and i!=j])
        worst[0]=max(worst[0],p0@e/den)
        for v in product([False,True],repeat=len(data)-1):
            keep=np.ones(len(p0),bool)
            for incl,(_,_,f,_,_) in zip(v,data[:i]+data[i+1:]):
                if incl: keep&=~f
            worst[1]=max(worst[1],p0@(e&keep)/((p0@keep)*x))
    def conditional(L,R):
        pp=p0.copy()
        for a,b,f,y,_ in data:
            if L<=a and b<=R: pp[f]=0.
        return pp/sum(pp)
    p=conditional(0,n)
    q=conditional(1,n-1)
    # All nonempty marginals vs product law
    for k in range(1,n+1):
        for I in combinations(range(n),k):
            bound=1/np.prod([1-x for l,r,e,x,c in data if any(l<=i<r for i in I)])
            code=sigma[:,I]@(3**np.arange(k))
            for d in (p,q):
                ratio=np.bincount(code,weights=d)/np.bincount(code,weights=p0)
                worst[2]=max(worst[2],max(ratio)/bound)
    left,right=np.indices((len(p),len(p)))
    def hybrid(a,b):
        safe=np.ones((*a.shape,n-1),bool)
        for l,r,f,x,c in data:
            if r==l+1: continue
            app=np.all((sigma[a,l:r]==c)|(sigma[b,l:r]==c),axis=-1)
            safe[:,:,l:r-1]&=~app[:,:,None]
            # Direct likelihood bound using a union over hybrid choices
            dom=1./np.prod([1-u for i,j,_,u,_ in data if l<j and i<r])
            best=(p[:,None]*q[None,:]*app).sum()
            worst[3]=max(worst[3],best/(dom**2*2**(r-l)*p0.dot(f)))
        return safe
    safe=hybrid(left,right)
    num=3**np.arange(n-1,-1,-1)
    def swap_test(use,out,q):
        pp=p[:,None]*q[None,:]
        a=np.where(out,sigma[right],sigma[left])@num
        b=np.where(out,sigma[left],sigma[right])@num
        worst[4]=max(worst[4],np.max(np.abs((pp-p[a]*q[b])*use)))
        worst[5]=max(worst[5],float(np.any((safe!=hybrid(a,b))&use[:,:,None])))
        aa=np.where(out,sigma[b],sigma[a])@num
        bb=np.where(out,sigma[a],sigma[b])@num
        worst[6]=max(worst[6],float(np.any(((aa!=left)|(bb!=right))&use)))
        return np.sum(pp*~use)
    use=np.any(safe,axis=-1)
    sel=np.argmax(safe,axis=-1)
    err=swap_test(use,np.arange(n)>sel[:,:,None],p)
    def dist(dq): return .5*np.sum(abs(dq))
    joint=(sigma[:,0,None]==np.arange(3)).T@(p[:,None]*(sigma[:,-1,None]==np.arange(3)))
    tv=dist(joint-joint.sum(axis=0)[None,:]*joint.sum(axis=1)[:,None])
    worst[7]=tv/(err+1.e-11)
    use=safe[:,:,1]&safe[:,:,2]
    mid=swap_test(use,np.broadcast_to(np.arange(n)==2,(len(p),len(p),n)),q)
    change=dist((p-q)@(sigma[:,2,None]==np.arange(3)))
    worst[8]=change/(mid+1.e-15)
    # enumerate all possible collections of dangerous interval sets
    active=[(l,r,x) for l,r,e,x,c in data if r-l>=2]
    combs=list(product((0,1),repeat=len(active)))
    for subset in combs:
        family=[(a,b) for (a,b,x),v in zip(active,subset) if v]
        f=[(b,a) for a,b in family]
        f.sort()
        lengths=np.zeros(n+1)
        for j in range(1,n+1):
            lengths[j]=max([lengths[j-1]]+[lengths[a]+b-a for b,a in f if b==j])
        covered={i for l,r in family for i in range(l,r)}
        worst[9]=max(worst[9],len(covered)/max(1,2*lengths[-1]))
        t=.37
        value=1.
        for count in range(1,n+1):
            for sets in combinations(family,count):
                if any(a<d and c<b for (a,b),(c,d) in combinations(sets,2)): continue
                value+=np.prod([np.expm1(t*(b-a)) for a,b in sets])
        worst[10]=max(worst[10],exp(t*lengths[-1])/value)
    print("finite product support",len(p),"interval tests",len(data),"hybrid pairs",len(p)**2)
    print("LLL, conditional bounds, domination, hybrids, three swap checks,"
          " two TV comparisons, disjoint cover and moment ratios",worst)
    assert max(worst)<1.0000001 and max(worst[4:7])<1.e-13
def physical():
    worst=np.zeros(12)
    for n in (2,3,4,5):
        I=np.eye(2**n)
        g=np.full(n,.0001)
        K=tensor(map(kick,g))
        h=rng.uniform(.16,1.34,n)
        J=rng.uniform(.12,1.43,n-1)
        u=unitary(h,J,g)
        s=configs(n)
        y=int(rng.integers(0,n))
        v=h.copy()
        v[y]+=.00001
        def data(h):
            u=unitary(h,J,g)
            a,V=eigen(u)
            ass=np.argmax(abs(V),axis=1)
            assert max(1-abs(V[np.arange(len(I)),ass]))<.05
            return a[ass],V[:,ass]
        z,V=data(h)
        zv,T=data(v)
        i,j=np.where(s[:,y,None]!=s[:,y])
        slopes=np.angle(z[i]*zv[j]/(zv[i]*z[j]))/(v[y]-h[y])
        worst[0]=max(worst[0],max(abs(slopes))/3.)
        worst[1]=max(worst[1],1/min(abs(slopes)))
        strength=.0000001
        dh=strength*.3**np.arange(n)
        dJ=strength*.3**np.arange(n-1)
        un=unitary(h+dh,J+dJ,g)
        F=K@np.diag(bare(dh,dJ))@K.conj().T
        worst[2]=max(worst[2],norm(un-F@u,2))
        tr=K@np.diag(bare(dh*(np.arange(n)<2),dJ*(np.arange(n-1)<2)))@K.conj().T
        worst[3]=max(worst[3],norm(tr-F,2)/(2*strength*.3**2/.7))
        zn,W=data(h+dh)
        zn,W=eigen(un)
        D=I
        P=[]
        Q=[]
        for k in range(n):
            O=np.diag(s[:,k])
            def E(L): return (L*np.diag(L.conj().T@O@L))@L.conj().T
            def sign(A):
                l,r=np.linalg.eigh(A)
                return (r*np.sign(l))@r.conj().T
            p=sign(E(V))
            q=sign(E(W))
            P.append(p)
            Q.append(q)
            worst[4]=max(worst[4],norm(p-V@O@V.conj().T,2))
            worst[5]=max(worst[5],norm(p-q,2)/(16*norm(E(V)-E(W),2)))
            old=D
            D=(D+q@D@p)*.5
            # sup telescoping through all product factors 
            worst[6]=max(worst[6],norm(D-old,2)/(.5*norm(p-q,2)+1.e-14))
            worst[7]=max(worst[7],max(norm(D@a-b@D,2) for a,b in zip(P,Q)))
        S,_=polar(D)
        worst[8]=max(worst[8],max(norm(S@a@S.conj().T-b,2) for a,b in zip(P,Q)))
        delta=sum(norm(p-q,2) for p,q in zip(P,Q))
        worst[9]=max(worst[9],norm(S-I,2)/delta)
        D1=I
        for p,q in zip(P[:-1],Q[:-1]): D1=(D1+q@D1@p)/2
        S1,_=polar(D1)
        worst[10]=max(worst[10],norm(S-S1,2)/(8*norm(D-D1,2)+1.e-14))
        test=np.diag(s[:,0])
        worst[11]=max(worst[11],norm(S@test@S.conj().T-S1@test@S1.conj().T,2)/
                            (2*norm(S-S1,2)+1.e-14))
    print("two slope ratios, local insertion error, tail ratio, sign identification and bound,"
          " polar increments, two intertwiners, three continuity ratios",worst)
    assert max(worst)<1.0001 and max(worst[[2,4,7,8]])<1.e-10
def thresholds():
    # threshold equalities are broken by a continuous auxiliary scalar
    x=1+(np.arange(100000)+.5)/1.e5
    gap=.02
    eps=.016
    strength=.18
    old=(gap>=x*eps)&(strength<=1/(4*x))
    worst=0.
    for step in (1.e-5,1.e-4,1.e-3):
        new=(gap-step>=x*eps)&(strength+step<=1/(4*x))
        a=abs(1./(4*strength)-1./(4*(strength+step)))+step/eps
        worst=max(worst,np.mean(old!=new)/(a+2/len(x)))
    print("threshold variation ratio",worst)
    assert worst<=1.
def balances():
    worst=np.zeros(7)
    for rate in (16.,24.,100.,300.):
        a=exp(-rate/2)
        d=2*a/(1-a)**2
        worst[0]=max(worst[0],d/(rate/2))
        for gap0 in (1,3,7,15,30):
            t=rate/4
            z=sum((gap0+k)*exp(k*(t+2*d+log(2.)-rate)) for k in range(1,101))
            worst[1]=max(worst[1],z/(t*gap0/4))
    for j in range(200,500):
        r=2**int(log(j/100,2.))
        s=2**(1+int(log(j*10,2.)))
        worst[2]=max(worst[2],j/(200.*r))
        worst[3]=max(worst[3],s/(4000.*r))
    b=1.e-10
    T=1.e23
    K=100
    k=1/(8*K)
    p=(1/(32*K))/(2.e4*K*K)
    worst[4]=max(worst[4],(4*p+5*log(2)/T)*1.e4*K)
    worst[5]=max(worst[5],(5+13*20)*b/k*200)
    worst[6]=max(worst[6],(10**4*3+1.e4*log(4))/(18*b*T))
    print("LLL product, dangerous cover, two radius, spacing, propagation, probability ratios",worst)
    assert max(worst)<1.0001
if __name__=="__main__":
    print("seed",seed)
    hard_constraints()
    physical()
    thresholds()
    balances()
