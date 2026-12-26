#!/usr/bin/env python3
"""Tests for the weighted angular inequalities in parity.md."""
import os
for key in ("MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[key]="1"
import numpy as np
import scipy.linalg as la
rgen=np.random.default_rng(775022)
stats={}
def check(k,x,y):
    ratio=np.atleast_1d(x)/y
    m=float(ratio.max())
    assert np.isfinite(m) and m<=1+1.e-7,(k,m)
    n,v=stats.get(k,(0,0.))
    stats[k]=n+ratio.size,max(v,m)
def close(k,x,y):
    check(k,np.abs(x-y),1.e-8*np.maximum(1.,np.abs(y)))
def op(X):return la.norm(X,2)
def scale(X,a):
    return a*X/max(1.e-13,op(X))
def herm(n):
    M=rgen.normal(size=(n,n))+1j*rgen.normal(size=(n,n))
    return M+M.conj().T
def test_matrices():
    for _ in range(30):
        r=2.**(-rgen.integers(6,10))
        h=r**rgen.uniform(1.,2.)
        ell=np.log2(2/r)
        n=25
        p0=rgen.normal(size=(1,3));p0/=la.norm(p0)
        u=rgen.normal(size=(n,3))
        p=p0*np.where(np.arange(n)%2==0,1,-1)[:,None]+u*r*.3
        p[::6]=u[::6]
        p[1]=p0*(1+h)
        p[2]=-p0*(1-h)
        p[0]=[.1,0.,0.]
        p[3]=p0*(1+30*r*ell)
        E=la.norm(p,axis=1)**2-1
        D=np.abs(E)+h
        dr=1/np.sqrt(np.outer(D,D))
        dist=la.norm(p[:,None,:]-p[None,:,:],axis=2)
        m=np.sqrt(r)
        A=herm(n)*(dist<=r)
        A*=.12/op(A*dr)
        B=herm(n)*(dist>=2-r)
        B*=m/op(B*dr)
        C=herm(n);C*=r/op(C*dr)
        W=A+B+C
        e=op(W)
        H=np.diag(E)-W
        # Scalar and transverse trial vectors.
        L=p/la.norm(p,axis=1)[:,None]
        Pi=la.block_diag(*(np.eye(3)-np.outer(x,x) for x in L))
        F=la.block_diag(*(la.null_space(x[None,:]) for x in L))
        HT=F.T@np.kron(H,np.eye(3))@F
        eS,S=la.eigh(H)
        eT,T=la.eigh(HT)
        gS=np.min(abs(eS));gT=np.min(abs(eT))
        x=S[:,np.argmin(abs(eS))]
        Zi=Pi@np.kron(x[:,None],np.eye(3))
        close("transverse mass",la.norm(Zi)**2,2.)
        for i in range(3):
            a=Zi[:,i]
            z=F@(gT*la.solve(HT,F.T@a))
            check("magnetic test norm",la.norm(z),1.)
            check("magnetic residual",la.norm(Pi@np.kron(H,np.eye(3))@z),gT)
            lhs=gT*la.norm(a)**2
            comm=Pi@np.kron(W,np.eye(3))-np.kron(W,np.eye(3))@Pi
            col=np.kron(x,np.eye(3)[i])
            rhs=np.vdot(z,Pi@np.kron(H,np.eye(3))@col+comm@col)
            close("projected equation",lhs,rhs)
        pole=(la.norm(p,axis=1)<.5)
        P=S[:,eS<0]@S[:,eS<0].conj().T
        check("occupied modes at pole",op((np.eye(n)-P)[:,pole]),2*e)
        w=p/np.maximum(.5,la.norm(p,axis=1)[:,None])
        U=np.diag(w[:,0]*w[:,1])
        def comm(X):return X@U-U@X
        check("Lipschitz angular multiplier",abs(np.diag(U)[:,None]-np.diag(U)[None,:]),8*dist+1.e-16)
        check("short weighted commutator",op(comm(A)*dr),40*r*op(A*dr))
        cut=abs(E)<=16*ell*r
        check("near back weighted commutator",op((comm(B)*dr)[cut][:,cut]),120*m*np.sqrt(ell*r))
        for y in 0.,h,r,.1:
            t=gS+y
            R=(S*((gS+y)/(eS-1j*y)))@S.conj().T
            for a in range(3):
                if a==0:
                    z=R@x
                elif a==1:
                    z=R[:,0]
                else:
                    z=R[:,3]
                X=la.norm(np.sqrt(D)*z)
                check("relative graph norm",X,8*np.sqrt(h+t))
                previous=la.norm((np.sqrt(D)*z)[abs(E)>(8*r)])
                for j in range(1,int(np.ceil(ell))+1):
                    cur=la.norm((np.sqrt(D)*z)[abs(E)>(8+4*j)*r])
                    check("outer graph recurrence",cur,2*t/np.sqrt(r)+.25*previous+2*(m+2*r)*X)
                    previous=cur
                check("outer graph tail",la.norm((np.sqrt(D)*z)[~cut]),4*t/np.sqrt(r)+8*(m+r)*X)
            lhs=op(R@comm(W)@R)
            check("weighted angular pairing",lhs,500*((ell*r+m*m)*(h+t)+m*t*np.sqrt((h+t)/r)))
            check("coarse pairing",lhs,500*(r+m)*(h+t))
def test_geometry():
    for count in [90,230,500]:
        i=np.arange(count)
        z0=1-2*(i+.5)/count;h0=np.sqrt(1-z0*z0)
        azimuth=i*np.pi*(np.sqrt(5)-1)
        u=np.stack((h0*np.cos(azimuth),h0*np.sin(azimuth),z0),axis=1)
        e=1./count
        q=u*(2+rgen.uniform(-e,e,(count,1)))
        for _ in range(200):
            a=rgen.normal(size=3);a/=la.norm(a)
            b=2.**(-rgen.integers(1,int(np.log2(count))))
            c=2.**(-rgen.integers(1,int(np.log2(count))))
            b,c=max(b,c),min(b,c)
            p=a*np.sqrt(1+rgen.uniform(-b,b))
            labels=abs(la.norm(q+p,axis=1)**2-1)<=c
            check("area bound on thickened annulus",labels.sum(),18*(c+np.sqrt(e*b))/e)
            if sum(labels):
                v=q[labels]+p
                y=v/la.norm(v,axis=1)[:,None]
                check("reflected chord",la.norm(y+a,axis=1),12*np.sqrt(b))
                if b<.125:
                    x=u[labels]
                    check("thin belt cosine",abs(x@a+(la.norm(p)**2+3)/(4*la.norm(p))),6*c)
def test_dyads():
    for t in [12,20,30,60,120,220,400,500]:
        e=2.**-t
        ell=t+1.
        for k in [0,t//3,t//2,t]:
            v=2.**(-k)
            b=2.**np.arange(-k,1,dtype=float)
            a=b[:,None];c=b[None,:]
            m=np.where(a>=c,np.minimum(e/np.sqrt(a),e**.75*a**.25),0.)
            check("annulus minimum sum",m.sum(axis=0),16*e**(5/6))
            cost=(np.sqrt(e)*a*np.sqrt(c)+a*m)*(v/a)*(v/c)
            check("dyadic angular sum",np.tril(cost).sum(),32*(ell*np.sqrt(e)*v**1.5+e**(5/6)*v))
            check("geometric sums",(v/b).sum(),2.)
            check("square root weights",(v/np.sqrt(b)).sum(),4*np.sqrt(v))
        check("absorbed logarithm",ell*e**(1/6),8.)
        for rr in [2.**-t]:
            # dimensionless version of the low-y integral.
            for q in [1.,2.,3.]:
                s=(q-1)*np.log(rr)
                g_rel=np.exp(s)
                check("low integral",np.logaddexp(0.,-s),3*ell)
                check("square root integral",2*(np.sqrt(g_rel+1)-np.sqrt(g_rel)),2.)
test_matrices()
test_geometry()
test_dyads()
for k,(n,m) in sorted(stats.items()):print(k,n,f"maximum ratio {m:.7g}")
def stronger_graph():
    # Dyadic model with a near-diagonal low-frequency term and a dense
    # backscattering term satisfying the two thin-shell row bounds.
    n=25
    largest=0.
    for _ in range(50):
        e=2.**-rgen.integers(6,13)
        ell=np.log2(2/e)
        b=np.r_[e,e,2.**rgen.integers(-int(ell-1),1,n-2)]
        E=b*rgen.uniform(.51,.99,n)*rgen.choice([-1.,1.],n)
        A=scale(herm(n)*(abs(E[:,None]-E[None,:])<3*e),e)
        B=herm(n)*np.minimum(b[:,None],b[None,:])*np.sqrt(e)/n
        B*=min(1,e/op(B))
        K=max(1,max(np.sum(abs(B)[:,b<=c],axis=1).max()/(np.sqrt(e)*c) for c in set(b)))
        H=np.diag(E)-A-B
        val,V=la.eigh(H)
        g=min(abs(val))
        for y in [0,e/2,e]:
            l=g+y
            z=V@((l/(val-1j*y))*V[0].conj())
            check("graph l1 first moment",sum(a*la.norm(z[b==a]) for a in set(b)),
                  128*(ell*l+e+K*e))
            largest=max(largest,g/e)
    print("first moment graph tests passed, max g/e",f"{largest:.7g}")
stronger_graph()
