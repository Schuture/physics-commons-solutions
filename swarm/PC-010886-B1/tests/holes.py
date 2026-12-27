"""Finite numerical checks on a 2 by 2 by 2 cube and each of its induced subgraphs.
Spin sums, positive projections, dyadic loss kernel and replica moment domination.
"""
import numpy as np
from itertools import product,combinations
from functools import cache
bits=np.arange(1<<8)
sp=2*((bits[:,None]>>np.arange(8))&1)-1.
def inds(A):return [i for i in range(8) if A&(1<<i)]
def parts(A):
    B=A
    while True:
        yield B
        if not B:return
        B=(B-1)&A
k=np.zeros((8,8))
for i in range(8):
    for j in range(i):
        if (i^j) in (1,2,4): k[i,j]=k[j,i]=.12+.09*((i+j)%5)
@cache
def G(A):
    x=sp*((A>>np.arange(8))&1)
    w=np.exp(np.sum((x@k)*x,axis=1)*.5)
    return w.mean(),x.T@(w[:,None]*x)/w.sum()
@cache
def conn(A,x,y):
    return G(A)[0]**2*G(A)[1][x,y]-sum(conn(B,x,y)*G(A^B)[0]**2 for B in parts(A) if B!=A and
                                     (B>>x)&1 and (B>>y)&1)
def masses(A,x,y):
    return [(B,conn(B,x,y)*(G(A^B)[0]/G(A)[0])**2)
            for B in parts(A) if (B>>x)&1 and (B>>y)&1]
V=255
eps=2e-10
def test_projection():
    worst=np.zeros(3)
    total=0
    for A in range(1,256):
        g=G(A)[1]
        w=np.arange(1.,9.)
        w=w*(g.diagonal()>0)
        w/=w.sum()
        # best positive projection, using the principal support of the maximizer
        proj=np.zeros(256)
        for B in parts(A):
            if B:
                i=inds(B)
                b=g[i,:]@w
                z=np.linalg.solve(g[np.ix_(i,i)],b)
                if z.min()>-eps: proj[B]=z@b
        for i in range(8):
            for B in parts(A):
                if B&(1<<i):proj[B]=max(proj[B],proj[B^(1<<i)])
        x=inds(A)[0]
        s=np.eye(8)[x]
        for B in parts(A):
            if not B: continue
            D=g-G(A^B)[1]
            t=np.array(inds(B))
            av=np.eye(8)[t].mean(0)
            h=(g@w)[t].max()
            tmp=av@g@av
            r=(g@av)[t].min()
            if proj[B] and r>eps:
                # F4, group bound by testing av, two-visit bound
                vals=[w@D@w/proj[B],proj[B]*r*r/(tmp*h*h),
                      proj[B]*r*r/(2*tmp*h*(w@g@av)+1e-99)]
                assert max(vals)<=1+eps
                worst=np.maximum(worst,vals)
                total+=1
    print('projection and row bounds',total,'largest ratios',worst)
def test_exponential():
    g=G(V)[1]
    z=G(V)[0]
    p=np.exp(np.sum((sp@k)*sp,axis=1)*.5)/(256*z)
    # average two small boxes at a time
    M=.11*np.eye(8)
    for b in (V,15,240,51,204):
        v=np.eye(8)[inds(b)].mean(0)
        M+=np.outer(v,v)
    e=np.linalg.eigvals(g@M).real
    u=.01/e.max()
    mu=np.trace(g@M)
    S=(sp[:,None,:]+sp[None,:,:])*.5
    T=(sp[:,None,:]-sp[None,:,:])*.5
    wt=p[:,None]*p[None,:]
    var=np.sum(S*(S@M),axis=2)*2
    tilt=np.exp(u*(mu-var))
    # compare bilinear moments through degree 12 to the Gaussian majorant
    c=np.array([1.,0,0,0,0,0,0])
    for l in e:
        from math import comb,factorial
        c=np.convolve(c,np.array([comb(2*i,i)*(l*l/4)**i for i in range(7)]))[:7]
    ratios=[]
    for H in (sp@M@sp.T,np.sum((S@M)*T,axis=2)):
        row=[]
        for i in range(1,7):
            r=np.sum(wt*(H**(2*i)))/(factorial(2*i)*c[i])
            assert r<=1+eps
            row.append(r)
        ratios.append(max(row))
    print('bilinear moment ratios',*ratios)
    best=0
    for x,y in product(range(8),repeat=2):
        expterm=sum(w*np.exp(u*np.trace(M@(g-G(V^B)[1]))) for B,w in masses(V,x,y))
        exact=2*np.sum(wt*T[:,:,x]*T[:,:,y]*tilt)
        assert expterm<=exact+eps
        assert exact<=2*np.sum(wt*tilt)+eps
        best=max(best,expterm/exact)
    print('exponential loss Jensen max',best)
    # Test the inequality used to multiply scales with nested (overlapping) kernels
    blocks=[]
    for j,b in enumerate((1,3,15,255)):
        v=np.eye(8)[inds(b)].mean(0)
        blocks.append(np.outer(v,v)/(v@g@v))
    gram=np.array([[np.trace(a@g@b@g) for a in blocks] for b in blocks])
    assert np.max(np.linalg.eigvals(sum(blocks)@g).real)<=np.sqrt(gram).sum(axis=1).max()+eps
    print('block norm bound',np.sqrt(gram).sum(axis=1).max())
if __name__=='__main__':
    test_projection()
    test_exponential()
    print('PASS')
