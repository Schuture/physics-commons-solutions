#!/usr/bin/env python3
"""Small tests of higher order mixed end derivatives and product separation."""
import os
for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[key]="1"
from math import exp,log,pi
from itertools import combinations,product
import numpy as np
from numpy.linalg import norm,svd,det
from verify_hierarchy import eigen,unitary,gap
from verify_motion import boundary,ratios
from verify_products import witness_graph,rational
from verify_sensitivity import spectrum
from verify_paths import edge,reordered
rng=np.random.default_rng(443958)

def poles():
    g=.41
    h=np.array([.61,1.17])
    J=np.array([.49])
    K=np.full(2,g)
    z,Q=eigen(unitary(h,J,K))
    L,P=boundary(Q)
    n=len(z);d=2*n
    mu,a,gamma=witness_graph(P)
    assert min(gap(ratios(z)),gap(L.diagonal()),gap(P.diagonal()))>1.e-5
    # change of P in left field
    M=z[None,:]-z[:,None]
    np.fill_diagonal(M,1)
    Y=-1j*L*z[:,None]/M
    np.fill_diagonal(Y,0.)
    q=Y.conj().T@P+P@Y
    W=abs(P)**2
    Wp=2*(P.conj()*q).real
    r=z[:,None]/z
    rp=-1j*r*(L.diagonal()[:,None]-L.diagonal())
    eps=1.e-5
    def data(x):
        w,U=spectrum(unitary(h+[x,0],J,K),z)
        return w,boundary(U)[1]
    test=[data(x) for x in (-eps,eps)]
    e1=norm((abs(test[1][1])**2-abs(test[0][1])**2)/(2*eps)-Wp)
    assert e1<1.e-6
    # vectors of coefficients for each oriented transition and signs
    E=np.eye(d)
    A=E[::2,None,:]-E[None,1::2,:]
    B=E[::2,None,:]+E[1::2,None,:]-E[None,::2,:]-E[None,1::2,:]
    T=np.triu_indices(n,1)
    like=np.sum((Wp[T]*(1+r[T])/(1-r[T])+2*W[T]*rp[T]/(1-r[T])**2)[:,None]*B[T],axis=0)
    def response(v):
        u=-4*v*np.sin(g)**2/(v-1)**2
        up=4*(v+1)*np.sin(g)**2/(v-1)**3
        b=Wp*(v+r)/(v-r)+W*(2*v*rp)/(v-r)**2
        bp=Wp*(-2*r)/(v-r)**2+W*rp*(2/(v-r)**2-4*v/(v-r)**3)
        return 1j*((up*b+u*bp)[:,:,None]*A).sum(axis=(0,1))-1j*up*like
    c=rng.normal(size=(n,2))
    v=.18+.87j
    def diff(z,P):
        return (rational(c,z,P,g,v+eps)-rational(c,z,P,g,v-eps))/(2*eps)
    est=(diff(*test[1])-diff(*test[0]))/(2*eps)
    e2=abs(est-response(v)@c.ravel())/(1+abs(est))
    assert e2<1.e-5
    mask=~np.eye(n,dtype=bool)
    res=[]
    err=0.
    for i,j in zip(*np.nonzero(mask)):
        x=r[i,j]
        f=-4j*x*(-4*x*np.sin(g)**2/(x-1)**2)*W[i,j]*rp[i,j]*A[i,j]
        res.append(f)
        v=x+1.e-9
        err=max(err,norm(response(v)*(v-x)**3-f)/(1+norm(f)))
    assert err<1.e-5
    smallest=min(norm(np.array(res)[:,s],2) for s in combinations(range(d),d-1))
    least=min(svd(np.array(res)[:,s],compute_uv=False)[-1] for s in combinations(range(d),d-1))
    assert least>gamma**2*gap(L.diagonal())*np.sin(g)**2/(d**2)
    # Reconstruct the cleared response from its degree bound on a complex circle
    # and compare Taylor recovery of its values at the old ratios.
    def poly(v): return response(v)*(v-1)**5*np.prod(v-r[mask])**3
    v0=np.exp(2j*np.arccos(np.cos(g)*np.cos(.37)))
    m=5+3*n*(n-1)
    N=4*(m+1)
    pts=np.exp(2j*pi*np.arange(N)/N)
    B0=np.fft.fft([poly(v*1.06) for v in pts],axis=0)/N
    excess=norm(B0[m+1:])/norm(B0)
    assert excess<1.e-9
    rows=B0[:m+1]/(1.06**np.arange(m+1))[:,None]
    rmin=min(svd(rows[:,s],compute_uv=False)[-1] for s in combinations(range(d),d-1))
    assert rmin>1.e-10
    # check change h -> v by complex variation (also term with dh/dv)
    def mapping(v):return np.arccos((np.sqrt(v)+1/np.sqrt(v))/(2*np.cos(g)))
    vprime=2j*v0*np.cos(g)*np.sin(.37)/np.sin(np.arccos(np.cos(g)*np.cos(.37)))
    assert abs(mapping(v0)-.37)<1.e-8
    ep=1.e-6
    assert abs((mapping(v0+ep)-mapping(v0-ep))/(2*ep)*vprime-1)<1.e-6
    print("resolvent and rational derivative errors %.5g %.5g, triple pole error %.5g"%(e1,e2,err))
    print("connected residues least singular %.6g, polynomial tail %.5g, coefficient least singular %.6g"%(least,excess,rmin))

def tensor():
    errs=np.zeros(9)
    for it in range(60):
        X,Y,Z=[rng.normal(size=(m,m+1)) for m in (3,2,2)]
        U=np.kron(X,np.kron(Y,Z))
        ix=rng.choice(len(U),5,replace=False)
        W=U[ix]
        v=svd(W,compute_uv=False)
        errs[0]=max(errs[0],np.prod([svd(A,compute_uv=False)[-1] for A in [X,Y,Z]])/v[-1])
        c=rng.normal(size=len(ix));c/=norm(c)
        errs[1]=max(errs[1],v[-1]/(np.sqrt(W.shape[1])*max(abs(c@W))))
        w=rng.normal(size=5)+1j*rng.normal(size=5)
        G=W*w[:,None]
        errs[2]=max(errs[2],abs(det(G@G.T)-np.prod(w**2)*np.prod(v**2))/(1+abs(det(G@G.T))))
        errs[3]=max(errs[3],abs(det(G@G.T))/(np.prod(abs(w)**2)*(v[0]**4*v[-1])**2))
        F=G[:3,:6]
        errs[4]=max(errs[4],abs(sum(det(F[:,j])**2 for j in combinations(range(6),3))-det(F@F.T))/(1+abs(det(F@F.T))))
        # Intermediate derivative thresholds on a genuine polynomial with
        # repeated zeros. Check the trigger and real-line measure estimate.
        d=it%7+1
        A=1.4
        scale=rng.uniform(.6,2.)
        x=np.linspace(-1.,1.,40001)
        p=np.poly1d([1.,-.01])**d*scale
        jets=np.array([np.polyder(p,j)(x) for j in range(d+1)])
        levels=np.exp(-np.linspace(20*A,10*A,d+1))[:,None]
        event=abs(jets[0])<=levels[0]
        hit=(abs(jets[:-1])<=levels[:-1])&(abs(jets[1:])>=levels[1:])
        assert np.all(~event|hit.any(axis=0))
        errs[5]=max(errs[5],max(hit.sum(axis=1)-1)*2/40000/(2*d*exp(-10*A/d)))
        t=rng.uniform(20.,100.)
        assert 1.1<2*.7
        for a in (1.1,1.5,2.):
            r=(1+a)/2
            e=t**r*log(t)
            errs[6]=max(errs[6],(a-r)*e/(t**a))
            errs[7]=max(errs[7],((.8*t)**a-(.7*t)**a)/((.9*t)**a-(.7*t)**a))
            errs[8]=max(errs[8],t**r/t**a)
    print("tensor selection, coefficient, clearing, singular bound, Cauchy-Binet, derivative triggers, exponents",errs)
    assert max(errs)<1.00001 and max(errs[[2,4]])<1.e-8

def mixed():
    # Two singleton children and one pair: check the least nonzero radial
    # coefficient of the mixed derivative AND a child-angle derivative of it.
    g=.41
    h=np.array([.39,.99,.90,.94])
    J=np.array([0.,.37,0.],complex)
    u=np.array([.41,.69])
    def path(y):
        h0=h+[0.,y,0.,0.]
        groups=[(h0[:1],[]),(h0[1:3],J[1:2]),(h0[3:],[])]
        data=[eigen(unitary(a,b,np.full(len(a),g))) for a,b in groups]
        z=np.kron(data[0][0],np.kron(data[1][0],data[2][0]))
        return z,h0
    z,h0=path(0.)
    radius=.12*gap(z)
    def test(y):
        h1=h0+[0.,y,0.,0.]
        U=unitary(h1,J,np.full(len(h0),g))
        vals,Q=reordered(U,z)
        target=[]
        for x,j in [(h1[:1],[]),(h1[1:3],J[1:2]),(h1[3:],[])]:
            a,b=eigen(unitary(x,j,np.full(len(x),g)))
            target.append((a,edge(a,b)[2]))
        ZZ,BB=[np.kron(i,np.kron(j,k)) for i,j,k in zip(*target)]
        align=np.argmin(abs(vals[:,None]-ZZ[None,:]),axis=1)
        pred=BB[align]*np.prod(u)
        measured=[]
        for p in radius*np.exp(2j*pi*np.arange(36)/36):
            jj=J.copy()
            jj[::2]=u*p
            measured.append(edge(*reordered(unitary(h1,jj,np.full(len(h1),g)),z))[2]/p**2)
        return np.mean(measured,axis=0),pred
    eps=3.e-4
    A,B=test(eps)
    C,D=test(-eps)
    err=max(abs((A-C)-(B-D)))/(2*eps*(1+max(abs((B-D)/(2*eps)))))
    print("mixed path, child gradient discrepancy %.6g"%err)
    assert err<.002
if __name__=="__main__":
    print("seed 443958")
    poles()
    tensor()
    mixed()
