#!/usr/bin/env python3
"""Higher products of quasienergies, connectivity, and Fourier checks."""
import os
for k in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[k]="1"
from math import pi
from itertools import combinations_with_replacement
import numpy as np
from numpy.linalg import norm
from scipy.sparse.csgraph import connected_components
from verify_hierarchy import unitary,kick,eigen,configs,Id,X,Z
from verify_sensitivity import spectrum,minsep
from verify_motion import boundary,ratios
from verify_encoder import basis
Y=np.array([[0,-1j],[1j,0]])
seed=443949
rng=np.random.default_rng(seed)
def comm(A,B):
    return norm(A@B-B@A,2)
def reduction():
    ratios_out=np.zeros(7)
    for n in range(2,6):
        d=2**n
        op=np.kron(np.eye(d//2),Z)
        for rep in range(20):
            g=rng.uniform(.16,.91)
            h=rng.uniform(.35,1.2,n)
            j=rng.uniform(.25,.96,n-1)
            U=unitary(h,j,np.full(n,g))
            W=unitary(h[:-1],j[:-1],np.full(n-1,g))
            q=np.kron(np.eye(d//4),Z)
            z,V=eigen(U)
            a=rng.integers(1,d)
            P=V[:,:a]@V[:,:a].conj().T if rep%2==0 else basis(d)
            e=max(comm(U,P),comm(op,P))
            ratios_out[0]=max(ratios_out[0],comm(U@op@U.conj().T,P)/(3*e))
            yy=np.kron(np.eye(d//2),Y)
            ratios_out[1]=max(ratios_out[1],comm(yy,P)*abs(np.sin(2*g))/(4*e))
            R=(P[::2,::2]+P[1::2,1::2])/2
            D=np.kron(R,Id)
            ratios_out[2]=max(ratios_out[2],norm(P-D,2)*abs(np.sin(2*g))/(5*e))
            A,B=[W*np.exp(t*1j*j[-1]*q.diagonal()) for t in (1,-1)]
            E=max(comm(R,A),comm(R,B))
            ratios_out[3]=max(ratios_out[3],E/(e+2*norm(P-D,2)))
            ratios_out[4]=max(ratios_out[4],comm(q,R)*abs(np.sin(2*j[-1]))/(2*E))
            ratios_out[5]=max(ratios_out[5],comm(W,R)/(E+comm(q,R)))
            ratios_out[6]=max(ratios_out[6],
                              (norm(P-D,2)+comm(R,W)+comm(q,R))*abs(np.sin(2*g)*np.sin(2*j[-1]))/(64*e))
    print("peeling commutator and averaging ratios",ratios_out)
    assert max(ratios_out)<1.00000001

def witness_graph(A):
    d=len(A)
    gap=minsep(A.diagonal())
    mu=0
    for val in sorted(abs(A[np.triu_indices(d,1)]),reverse=True):
        tree=abs(A)>=val-1.e-14
        np.fill_diagonal(tree,False)
        if connected_components(tree,directed=False)[0]==1:
            mu=val
            break
    gam=mu*gap/(4*d)
    G=abs(A)>=gam
    np.fill_diagonal(G,False)
    H=np.kron(G,np.array([[0,1],[1,0]],dtype=bool))
    assert connected_components(H,directed=False)[0]==1
    return mu,gap,gam
def rational(c,z,P,g,v):
    u=-4*v*np.sin(g)**2/(v-1)**2
    D=0j
    for i in range(len(z)):
        for j in range(len(z)):
            r=z[i]/z[j]
            D+=1j*u*abs(P[i,j])**2*(c[i,0]-c[j,1])*(v+r)/(v-r)
            if i<j:
                D+=1j*(1-u)*abs(P[i,j])**2*(sum(c[i])-sum(c[j]))*(1+r)/(1-r)
    return D
def poly(c,z,P,g,v):
    r=np.array([z[i]/z[j] for i in range(len(z)) for j in range(len(z)) if i!=j])
    return rational(c,z,P,g,v)*(v-1)**3*np.prod(v-r)
def pole(c,z,P,g,i,j):
    v=z[i]/z[j]
    u=-4*v*np.sin(g)**2/(v-1)**2
    r=[z[a]/z[b] for a in range(len(z)) for b in range(len(z)) if a!=b and (a,b)!=(i,j)]
    return (1j*u*abs(P[i,j])**2*(c[i,0]-c[j,1])*2*v)*(v-1)**3*np.prod(v-r)
def products(z,k):
    return np.array([np.prod(z[list(ids)]) for ids in combinations_with_replacement(range(len(z)),k)])
def residues():
    worst=np.zeros(7)
    min_graph=np.ones(3)
    for n in (2,3):
        d=2**n
        for rep in range(18):
            g=rng.uniform(.2,.68)
            h=rng.uniform(.3,2.,n)
            j=rng.uniform(.18,1.15,n-1)
            z,V=eigen(unitary(h,j,np.full(n,g)))
            P=boundary(V)[1]
            mu,a,gam=witness_graph(P)
            min_graph=np.minimum(min_graph,[mu,a,gam])
            H=rng.uniform(.305,.445)
            w=np.arccos(np.cos(g)*np.cos(H))
            v=np.exp(2j*w)
            t,W=spectrum(kick(g)@np.diag(np.exp(-1j*np.array([H,-H]))),
                         np.exp(-1j*np.array([w,-w])))
            T=boundary(W)[1]
            worst[0]=max(worst[0],abs(abs(T[0,1])**2+4*v*np.sin(g)**2/(v-1)**2))
            J=np.kron(P,T)
            y=np.kron(z,t)
            ratio=y[:,None]/y
            A=(1j*(1+ratio)/(1-ratio+np.eye(2*d)))*(1-np.eye(2*d))
            cur=np.sum(abs(J)**2*A,axis=1).real
            for i in range(4):
                k=i+1
                c=rng.multinomial(k,[1/(2*d)]*(2*d))-rng.multinomial(k,[1/(2*d)]*(2*d))
                if not c.any(): c[0],c[-1]=1,-1
                c=c.reshape(d,2)
                q=rational(c,z,P,g,v)
                worst[1]=max(worst[1],abs(q-cur@c.ravel())/(1+abs(q)))
                row,col=max(((a,b) for a in range(d) for b in range(d) if a!=b and c[a,0]!=c[b,1]),
                            key=lambda e:abs(P[e]))
                assert abs(P[row,col])>=gam-1.e-13
                r=z[row]/z[col]
                res=pole(c,z,P,g,row,col)
                assert res!=0
                # evaluate close to the removable pole after clearing denominators
                b=poly(c,z,P,g,r*(1+1.e-9))
                worst[2]=max(worst[2],abs(b-res)/(1+abs(res)))
                if n==2:
                    m=d*(d-1)+3
                    N=2*(m+1)
                    s=np.exp((2j*pi*np.arange(N))/N)*1.014
                    # radial circles keep clear of 1 and the transition poles
                    co=np.fft.fft([poly(c,z,P,g,x) for x in s])/N/(1.014**np.arange(N))
                    worst[3]=max(worst[3],max(abs(co[m+1:]))/(1+max(abs(co))))
                    worst[4]=max(worst[4],abs(np.polynomial.polynomial.polyval(r,co)-res)/(1+abs(res)))
                    worst[5]=max(worst[5],abs(res)/((m+1)*max(abs(co))))
            # Taylor test on bond J
            step=2.e-4*minsep(y)
            z1,V1=spectrum(unitary(np.r_[h,H],np.r_[j,step],np.full(n+1,g)),y)
            der=J.diagonal().real
            err=max(abs(-np.angle(z1*y.conj())-step*der-.5*step**2*cur))
            worst[6]=max(worst[6],err*minsep(y)**2/(100*step**3))
    print("minimum connectivity, velocity separation, odd-cycle threshold",min_graph)
    print("one-site, curvature and pole errors, degree and residue checks,"
          " coefficient ratio, Taylor ratio",worst)
    assert max(worst[:5])<1.e-4 and max(worst)<1.000001
def multiset_test():
    gaps=np.ones(5)
    worst=np.zeros(3)
    for _ in range(20):
        g=rng.uniform(.2,.7)
        h=rng.uniform(-1.,2.,2)
        J=rng.uniform(.3,.7,1)
        z,V=eigen(unitary(h,J,np.full(2,g)))
        for k in range(1,6):
            b=products(z,k)
            gaps[k-1]=min(gaps[k-1],minsep(b))
            q=len(b)
            assert q==(k+1)*(k+2)*(k+3)//6
            # check symmetric-power trace by a direct cycle-index recursion
            p=[1.]
            for i in range(1,k+1):
                p.append(sum(p[-j]*sum(z**j) for j in range(1,i+1))/i)
            worst[0]=max(worst[0],abs(sum(b)-p[-1]))
            worst[1]=max(worst[1],abs(np.prod(b)-np.prod(z)**(k*q//4)))
    for rep in range(150):
        a,b,c=rng.normal(size=3)
        if rep%2:
            c=b*b/(4*a)
        eps=10.**rng.uniform(-6.,-1.)
        grid=np.linspace(0.,1.,10001)
        vol=max(0,(abs((a*grid+b)*grid+c)<=eps).sum()-4)/10000
        worst[2]=max(worst[2],vol/(8*np.sqrt(eps/abs(a))))
    print("two-spin minimum multiset gaps k=1..5",gaps)
    print("trace, determinant identities and quadratic sublevel ratio",worst)
    assert min(gaps)>0 and max(worst)<1.e-7+1
if __name__=="__main__":
    print("seed",seed)
    reduction()
    residues()
    multiset_test()
