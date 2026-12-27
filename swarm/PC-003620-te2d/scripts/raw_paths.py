#!/usr/bin/env python3
"""Small path expansions, exact label identities, averaging, and jitter tests."""
import numpy as np
from math import pi
from collections import defaultdict
from itertools import product
from raw_flow import data
rng=np.random.default_rng(107492)
def one(n,m):
    c=1e-6
    h,z,v,e,G,G0,U,a=data(n,c)
    phase=rng.random(n)*2*pi
    eta=np.exp(1j*np.r_[phase,-phase])
    adj=[[] for i in range(2*n)]
    zero=(0,0)
    for j in range(2*n):
        row=adj[j]
        row.append((j,zero,(),1.))
        for lag in range(-5,6,2):
            k=(j+n+lag)%(2*n)
            row.append((k,zero,(),abs(G[j,k])))
        for i in (-2,-1,1,2):
            for l in (-2,-1,1,2):
                if l<=i or (l-i)%2==0:continue
                k=(j+n+i+l)%(2*n)
                d=z[j]+z[(j+i+l)%(2*n)]-z[(j+i)%(2*n)]-z[(j+l)%(2*n)]
                b=[(j,-1),(j+i,1),(j+l,1),(j+i+l,-1)]
                w=tuple((r%n,(-1)**((r%(2*n))//n)*s) for r,s in b)
                u=eta[j].conjugate()*eta[(j+i)%(2*n)]*eta[(j+l)%(2*n)]*eta[k]
                assert abs(u-np.exp(1j*sum(phase[r]*s for r,s in w)))<1e-14
                assert np.all(d==-sum(z[r]*s for r,s in w))
                row.append((k,tuple(d),w,abs(G0[(j+i)%(2*n),(j+n+l)%(2*n)])))
    # Enumerate all paths in this sampled degree, using nonnegative majorants.
    table=defaultdict(float)
    dest={}
    charge=np.zeros(n,dtype=np.int8)
    def visit(j,x,y,m,a):
        if m:
            for k,d,w,b in adj[j]:
                for r,s in w:charge[r]+=s
                visit(k,x+d[0],y+d[1],m-1,a*b)
                for r,s in w:charge[r]-=s
            return
        if x==0 and y==0:return
        key=charge.tobytes()
        if key not in table:
            assert np.any(charge)
            assert tuple(-charge@z[:n])==(x,y)
            dest[key]=(x,y)
        assert dest[key]==(x,y)
        table[key]+=a
    for j in range(2*n):visit(j,0,0,m,1/(2*n))
    weights=np.array(list(table.values()))
    total=max(sum(t[-1] for t in row) for row in adj)**m
    assert weights.sum()<=total+1e-10
    assert weights.max()<=8*m*total/(2*n)+1e-12
    moment=weights@weights
    assert moment<=8*m*total**2/(2*n)+1e-12
    print('N',n,'degree',m,'characters',len(table),'second moment',round(moment,8),
          'N*moment / (4m S^(2m))',round(n*moment/(4*m*total**2),7))
    if n==9:
        # Mean over sampled independent complex phases. Frequencies compare at
        # a common final offset. A single scalar sum also checks orthogonality.
        arr=np.frombuffer(b''.join(table),dtype=np.int8).reshape((-1,n)).astype(float)
        phases=rng.uniform(0,2*pi,(n,600))
        obs=np.mean(abs(weights@np.exp(1j*(arr@phases)))**2)
        assert abs(obs/moment-1)<.4
        print('  phase mean versus exact ratio',round(obs/moment,5))
    # Independent jitter on two integer coordinates. Weight of pairs reaching
    # a common nonzero offset has a deterministic diagonal contribution.
    if n==13:
        K=32
        arr=np.frombuffer(b''.join(table),dtype=np.int8).reshape((-1,n)).astype(np.int64)
        samples=[]
        for _ in range(50):
            zz=K*z[:n]+rng.integers(-K//4,K//4+1,(n,2))
            _,idx=np.unique(arr@zz,return_inverse=True,axis=0)
            b=np.bincount(idx.ravel(),weights=weights)
            samples.append(b@b)
        print('  jittered mean collision sum',round(np.mean(samples),8),
              'bound',round(moment+weights.sum()**2/(1+K//2)**2,8))
        assert np.mean(samples)<moment+weights.sum()**2/(1+K//2)**2
    if m==2:
        # A repeated two-step loop can accumulate a multiple of FOUR in the
        # vertex exponents and still have nonzero displacement.
        d=z[0]+z[3]-z[1]-z[2]
        coeff=np.array([-4,4,4,-4])
        assert np.any(d) and np.all(coeff@z[:4]==-4*d)
        assert np.all(coeff%4==0)
def extended_product(n=9,B=3):
    h,z,v,e,G,G0,U,a=data(n)
    phase=np.exp(2j*pi*rng.random(n))
    eta=np.r_[phase,phase.conj()]
    x=2+1.3j
    w=eta*np.exp(1j*(v*x.conjugate()).real)
    signs=np.array(list(product([-1.,1.],repeat=n)))
    A=np.zeros((n,n),complex)
    raw=np.zeros(len(signs),complex)
    H=np.zeros((n//B,len(signs)))
    for j in range(2*n):
        for l in range(1,n,2):
            k=(j+l)%(2*n)
            r,s=j%n,k%n
            a=G0[j,(k+n)%(2*n)]*w[j]*w[k]
            raw+=a*signs[:,r]*signs[:,s]
            if j//n==k//n and r//B==s//B:
                H[r//B]+=a.real*signs[:,r]*signs[:,s]
            else:
                A[r,s]+=a/2
                A[s,r]+=a/2
    assert np.max(abs(raw.imag))<1e-14 and np.max(abs(A.imag))<1e-14
    assert np.max(abs(raw-H.sum(axis=0)-np.einsum('si,ij,sj->s',signs,A,signs)))<1e-12
    assert np.sum(A.real**2)<=10*n*(1+np.log(B))/B
    assert (H*H).sum(axis=0).mean()<=.18*n
    si=signs[:,[0,4,6]].T
    for i in range(n//B):
        mask=(np.arange(n)//B==i)&(np.arange(n)%2==0)
        w=signs.copy()
        w[:,mask]*=-1
        p=((w+1)/2).astype(int)@(1<<np.arange(n-1,-1,-1))
        assert np.max(abs(si*H-(si*H)[:,p]))==0
    print('complex-phase product at all',len(signs),'sign vectors passed')
def uniform_bounds():
    for l in [1e8,1e10,1e15]:
        assert 1+np.sqrt(l)<=l/2
        assert np.log(2000)+4*np.log(l)<.01*l
        assert 2*np.log(2e12)+6*l+2*(1+np.sqrt(l))<8*l
        assert 2*np.log(2e12)+10*l+2*(1+np.sqrt(l))<12*l
        assert 6*np.exp(-5)+1e-5<.5
    for J in [8,16,100,1024,4096]:
        b=np.floor(J/4)
        assert (np.sqrt(2)/2+np.sqrt(2)*b)/J<1
        assert 1/(2*b+1)**2<=16/J**2
    Y=1e12
    assert .3*4*100*(1+np.log(2+Y))/Y<1e-5
    for h in np.geomspace(1e-90,1e-30,50):
        assert 2*np.sqrt(1+.259*h*h)*4e-6+500*(1e4*(pi/h)**.05)**3*h<1e-5
    print('growth, rounding and degree comparisons passed')
if __name__=='__main__':
    for n in (9,13,25,49,97):
        for m in (1,2,3):one(n,m)
    extended_product()
    uniform_bounds()
