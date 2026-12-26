"""Tests of the boundary term and energy averaging for a fine angular reference."""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[k]='1'
import numpy as np
from numpy.linalg import norm, eigvalsh, eigh
from filtered_matrix import dyad,star,herm
rng=np.random.default_rng(509)
def angle(n,d,u,K):
    level=K*u
    v=np.linspace(-.32,.32,n)
    m=np.floor(v/d)
    # Arbitrarily label two modes as a separate boundary cell
    m[[2,-2]]=100
    exc=(m[:,None]==100)|(m[None,:]==100)
    kin=np.diag(np.linspace(-.1,.1,n))
    V=herm(n)
    ang=np.diag(2*np.cos(v))
    delta=.065
    S=delta*V*((m[:,None]!=m)&(~exc))
    E=delta*V*((m[:,None]!=m)&exc)
    B=kin-delta*V
    F0=B+E+S
    T=herm(n)
    x=np.linspace(-.08,.08,2201)
    dx=x[1]-x[0]
    H=B+ang*x[:,None,None]+(x**2)[:,None,None]*T
    F=H+E+S
    l,U=eigh(H)
    e,Z=eigh(F)
    mask=abs(l)<=u
    J=U*mask[:,None,:]
    P=J@star(J)
    EF=star(Z)@P@Z
    absF=(Z*abs(e[:,None,:]))@star(Z)
    det=star(J)@absF@J
    q,Q=eigh(det)
    # Compression with a smaller threshold than used in the proof
    Q=J@(Q*(q>5*level)[:,None,:])
    nt=np.sum(q>5*level)*dx
    Bp=Q@star(Q)
    a=np.trace(absF@Bp,axis1=1,axis2=2).real
    b=np.trace(Bp,axis1=1,axis2=2).real
    radii=dyad(np.array([0.]),level)[0][:,0]
    sf=sum(r*e/(e**2+r**2) for r in radii)
    assert abs(sf).max()<5
    A=(Z*sf[:,None,:])@star(Z)
    g=np.abs(np.trace(Bp@A@S,axis1=1,axis2=2))
    c=np.abs(np.trace(Bp@A@E,axis1=1,axis2=2))
    assert np.all(a<=(level+15*u)*b+3*(g+c)+1.e-10)
    # rank-one factorization bound on the exceptional interaction
    R=np.sqrt(np.abs(e)+level)
    trace=norm(E,ord='nuc')
    m1=norm(np.sum(A@P@A,axis=0),2)*dx
    m2=norm(np.sum(P,axis=0),2)*dx
    rat=c.sum()*dx/(np.sqrt(m1*m2)*trace)
    assert rat<1 and m1<300*u and m2<4*u
    # Freeze rational factors and check integrated bounds in x
    ents=[]
    for r in radii:
        j=1000
        A0=F[j]+1j*r*np.eye(n)
        window=abs(x-x[j])<=r/80
        resol=Z[:, :, :]*(r/(e[:,None,:]+1j*r))
        resol=resol@star(Z)
        # (F+ir)^-1(Fc+ir) = (I+(Fc+ir)^-1(F-Fc))^-1
        U0=resol[window]@A0/r
        assert norm(U0[0],2)<1.1
        z=norm(np.sum(star(U0)@P[window]@U0,axis=0),2)*dx/u
        assert z<10
        ee=norm(np.sum(star(resol)@P@resol,axis=0),2)*dx/u
        assert ee<40
        ents.append([ee,z])
    # Check separate Hilbert-Schmidt charge and perturbed rank in the good part
    mag=np.sum(abs((star(Z)@S@Z)/(R[:,:,None]*R[:,None,:]))**2)*dx
    mG=np.sum(mask)*dx
    assert nt<1.e4*(mag+trace)/K
    print('d %.4g u %.3g K %.3g low %.6g bad %.6g exc ratio %.6g full and frozen %.6g %.6g'%(
        d,u,K,mG,nt,rat,*np.max(ents,axis=0)))
def count():
    # Weighted edge sum under further intersection with arbitrary coarse groups
    p=np.linspace(-.4,.4,10000)
    for d in (.14,.082,.031,.017):
        j=np.floor(p/d)
        C=np.floor((p+.01)/.32)
        count=0.
        for lag in [1,23,155,1200]:
            if lag>=len(p):continue
            same=C[lag:]==C[:-lag]
            crossing=j[lag:]!=j[:-lag]
            count=max(count,(same&crossing).sum()/lag)
        print('d %.4g lag-normalized cost times d %.6g'%(d,count*d))
        assert count*d<2
if __name__=='__main__':
    angle(9,.16,.001,1)
    angle(12,.085,.0008,2.5)
    angle(12,.05,.0014,4)
    count()
    print('PASS')
