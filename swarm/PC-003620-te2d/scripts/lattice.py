#!/usr/bin/env python3
"""Tests for the prescribed lattice, filling fraction, and coated disks.
These are finite examples. They do not assume a gap at small polygon sizes.
"""
from math import pi, log, exp, sqrt
from itertools import product
from collections import Counter
import numpy as np
from numpy.linalg import norm,det,inv,solve
from scipy.special import j1
from scipy.linalg import eigvalsh,block_diag

rng=np.random.default_rng(7113409)
counts=Counter()
peaks=Counter()
def check(name,x,b,tol=5.e-11):
    r=float(np.max(np.asarray(x)/b))
    counts[name]+=1
    peaks[name]=max(peaks[name],r)
    assert r<=1.+tol,(name,x,b,r)
def close(name,x,y,atol=5.e-12):
    check(name,np.max(np.abs(x-y)),atol)
def reciprocal():
    for _ in range(800):
        t=rng.uniform(0,2*pi)
        Q=np.array([[np.cos(t),-np.sin(t)],[np.sin(t),np.cos(t)]])
        g=10**rng.uniform(-10,1)
        length=10**rng.uniform(7,9)/g
        p=rng.uniform(-.5,.5)
        q=rng.uniform(1,100)
        L=Q@np.array([[length,p*length],[0,length*q]])
        G=2*pi*inv(L.T)
        check('basis length',norm(G,axis=0),8/length)
        target=g*np.eye(2)/2
        M=np.rint(solve(G,target))
        D=G@M/g
        C=.5*inv(D.T)
        check('basis rounding',norm(D-np.eye(2)/2,2),1.e-5)
        check('lattice inclusion',norm(inv(C*4*pi/g)@L-M.T),5.e-5)
        check('shape error',norm(C-np.eye(2),2),3.e-5)
        check('dual area',1.,abs(det(inv(D.T))))
        theta=np.arange(30)*2*pi/30
        w=np.stack([np.cos(theta),np.sin(theta)])
        v=g*D@np.rint(solve(g*D,w))
        check('vertices rounded',norm(w-v,axis=0),g)
        for B in [1.5,3,6]:
            A=inv(D.T)
            vs=np.arange(-int(B**2),int(B**2)+1)
            V=A@np.array(list(product(vs,repeat=2))).T
            W=V[:,(norm(V,axis=0)<=B**2)&(norm(V,axis=0)>0)]
            check('angular centers',W.shape[1],9*B**4)
            if W.shape[1]>1:
                ang=np.unique(np.round(np.arctan2(*W),12))
                dist=np.diff(np.r_[ang,ang[0]+2*pi])
                # Collinear integer multiples should count only once.
                check('angular separation',1/B**4,np.min(dist[dist>1.e-10]))
    print('Real and reciprocal lattice tests passed.')
def shape(i):
    Z=rng.normal(size=(2,2))
    D=.5*np.eye(2)+i*Z/norm(Z,2)
    return .5*inv(D.T)
def moments():
    # The analogous Newton iteration with unit pitch and distorted square.
    # Use density 1 + c cos(wx), so centroid integration is elementary.
    from scipy.optimize import brentq
    for n in [12,20]:
        w=2*pi/n
        for frac,sign in product((.5,.33,.06,1.e-4),(-1,1)):
            C=shape(9.9e-6)
            rad=sqrt(frac*det(C)/pi)
            check('ellipse fits',norm(inv(C),2)*rad,.4)
            col=lambda x:x+.018*np.sin(w*x)/w
            boundaries=np.array([brentq(lambda x:col(x)-k,-.1,n+.1) for k in range(n+1)])
            a,b=boundaries[:-1],boundaries[1:]
            I=lambda x:x**2/2+.018*(x*np.sin(w*x)/w+np.cos(w*x)/(w*w))
            x=I(b)-I(a)
            z0=np.array(list(product(x,np.arange(n)+.5)))
            q=np.array([(l,j) for l in range(4) for j in range(-3,4)
                        if (l>0 or j>0) and l*l+j*j<=10])
            target=np.where((q[:,0]==1)&(q[:,1]==0),.009,0)
            q=w*q
            k=solve(C.T,q.T).T
            t=rad*norm(k,axis=1)
            amp=2*j1(t)/t
            z=z0.copy()
            for _ in range(4):
                val=amp[:,None]*np.exp(-1j*(q@z.T))/len(z)
                err=target-val.sum(1)
                J=(-1j*val[:,:,None]*q[:,None,:]).reshape(len(q),-1)
                jac=np.r_[J.real,J.imag]
                dz=(jac.T@solve(jac@jac.T,np.r_[err.real,err.imag])).reshape(-1,2)
                nxt=amp*np.mean(np.exp(-1j*(q@(z+dz).T)),axis=1)
                check('affine disk Taylor',np.abs(target-nxt),
                      2.e-14+.5*norm(q,axis=1)**2*np.max(norm(dz,axis=1))**2)
                z+=dz
            close('moments with prescribed sign',sign*frac*target,sign*frac*nxt)
            check('Newton travel',norm(z-z0,axis=1),.02)
            check('packing area',len(z)*pi*rad**2/(det(C)*n*n),frac)
            Z=z@C.T
            delta=1.e-6*rng.normal(size=2)
            Z[0]+=delta
            pert=amp*np.mean(np.exp(-1j*k@Z.T),axis=1)
            check('broken moment error',abs(pert-nxt),norm(k,axis=1)*norm(delta)/len(z)+1.e-14)
            delta=z[0]-z[0]+solve(C,delta)
            z[0]+=delta
            delta=z[:,None,:]-z[None,:,:]
            delta-=n*np.rint(delta/n)
            d=norm(delta@C.T,axis=-1)+np.eye(len(z))*n
            check('clearance',.08,np.min(d)-2*rad)
            # A putative period takes 0 to i and 1 to some j. Test all i.
            A=z[1]+z[1:]-z[0]
            dif=A[:,None,:]-z[None,:,:]
            dif-=n*np.rint(dif/n)
            check('no extra period',1.e-11,norm(dif,axis=-1).min())
    a=1.e-4
    check('Hessian budget',1.02*2*sqrt(2)*5*exp(20*a),16)
    check('dual derivative',.5,.98-2*a*16)
    check('initial dual residual',8*(.55+.16),6)
    check('iteration ratio',32*6*a*a,.001)
    check('center moves',12*a/(1-.001),.02)
    print('Newton iteration with variable fraction and period removal passed.')
def schur():
    for n in (6,13,31):
        m=n//2
        for frac,delta in product((.5,.1,.001),(.002,.05)):
            # Use an exact projection onto a collection of vectors having
            # squared low weights f (1+u), allowing an arbitrary high block.
            X=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
            U=np.linalg.qr(X[:m,:m])[0]
            V=np.linalg.qr(X[m:,:m])[0]
            p=frac*(1+.01*rng.uniform(-1,1,m))
            W=np.vstack([U*np.sqrt(p),V*np.sqrt(1-p)])
            P=W@W.conj().T
            close('minority projection',P@P,P)
            J=np.eye(n)
            check('low projection square',norm(P[:,:m],2)**2,2*frac)
            for sign in (1,-1):
                f=frac if sign>0 else 1.-frac
                beta=sign*delta/(1+f*delta)
                mass1=J+beta*(P-frac*J)
                A=mass1[:m,:m].copy()
                A+=np.eye(m)*delta**2*frac*.5
                mass0=block_diag(A,np.eye(n-m))
                for te in (False,True):
                    t=rng.uniform(0,2*pi,n)
                    r=np.r_[rng.uniform(.9,1.1,m),rng.uniform(2.05,4,n-m)]
                    d=np.vstack([np.diag(r*np.cos(t)),np.diag(r*np.sin(t))])
                    H=d@d.T if te else d.T@d
                    mass=[np.kron(np.eye(1+int(te)),X) for X in (mass0,mass1)]
                    I=np.tile(np.arange(n)<m,1+int(te))
                    def S(M,E):
                        W=H-E*M
                        high=W[np.ix_(~I,~I)]
                        R=W[np.ix_(~I,I)]
                        check('off diagonal',norm(R,2),2*delta*sqrt(frac))
                        check('high inverse',norm(inv(high),2),2)
                        return W[np.ix_(I,I)]-R.conj().T@solve(high,R)
                    E=1.
                    check('Schur comparison',norm(S(mass[0],E)-S(mass[1],E),2),18*frac*delta**2)
                    a,b=(eigvalsh(H,u) for u in mass)
                    for e,f in [(a,b),(b,a)]:
                        for E in e[(.75<e)&(e<1.25)]:
                            check('spectral distance',min(abs(f-E)),24*frac*delta**2)
    print('Dilute Schur test for two polarizations passed.')
def coatings():
    # Unit outer radius. Check continuity, normal flux and the integrals
    # of gradients and fluxes under affine, then oscillatory tests.
    cos=np.cos
    sin=np.sin
    for delta,p,sg in product((.1,.01,1.e-4),(.5,.1,1.e-3,1.e-9),(1,-1)):
        b=1.+(sg<0)*delta
        m=1.+(sg>0)*delta
        A=b+sg*delta*p
        t=sg*delta/(2+delta)
        F=lambda v:b*(1.+t*v)/(1.-t*v)
        chi=2*A/((2+delta)*(1.-(t*p)**2))
        check('linear coefficient',abs(chi-1),2*delta)
        check('mean shift',abs(F(p)-A),2*delta**2*p+5.e-16)
        for u in (.0008*p*delta,-.0008*p*delta,.015*p*delta):
            P=p+A*u/(sg*delta)
            residual=F(P)/F(p)-1.-chi*u
            check('nonlinear remainder',abs(residual),10*u**2+1.e-15)
            check('profile deviation',abs(P/p-1.),.02)
            check('arithmetic density',abs((b+sg*delta*P)/A-1.-u),5.e-16)
            r=sqrt(P)
            L=1/(1+t*P)
            c=L*(1+t)
            close('inner continuity',c,L*(1+t*P/r**2))
            close('outer continuity',1.,L*(1+t*P))
            close('normal flux inside',c/m,L*(1-t*P/r**2)/b)
            close('normal flux outside',1/F(P),L*(1-t*P)/b)
            # Averaging the dipole gradient over each circle cancels.
            close('gradient mean',P*c+(1-P)*L,1.)
            close('flux mean',P*c/m+(1-P)*L/b,1/F(P))
            angles=np.linspace(0.,2*pi,41,endpoint=False)
            n=np.stack([cos(angles),sin(angles)],axis=1)
            e=np.array([.6,.8])
            X=e-2*n*(n@e)[:,None]
            alpha=np.geomspace(r,1.,70)
            dip=(P/alpha**2)[:,None,None]*X[None,:,:]
            field=L*(e+t*dip)
            flux=field/b-e/F(P)
            check('corrector gradient',norm(field,axis=-1),2.)
            check('corrector size',abs((L*(1+t*P/alpha**2)-1)*alpha),2.)
            close('angular mean',field.mean(axis=1),L*e)
            # Area weights in r^2 with midpoint quadrature. For the affine
            # and constant tests the angular sum already cancels the dipole.
            RR=np.sqrt(P+(1-P)*(np.arange(90)+.5)/90)
            flux=(L*(e+t*(P/RR**2)[:,None,None]*X[None,:,:])/b-e/F(P))
            core=c*e/m-e/F(P)
            close('flux defect mean',P*core+(1-P)*flux.mean(axis=(0,1)),0.)
            for size in (.2,.02,.002):
                test=np.exp(1j*size*RR[:,None]*(n@e))
                value=P*core+(1-P)*(test[:,:,None]*flux).mean(axis=(0,1))
                check('moving weak test',norm(value),2.*size)
    print('Two-material coated disks passed.')
def grouping():
    # Greedy grouping with moderate thresholds. Force all but one
    # available scale to be crossed by an adjacent pair.
    for m in range(1,8):
        near=.001
        far=100.
        R=1.e3
        for j in range(2*m):
            diff=np.array([R**(-2*k) for k in range(2*m) if k!=j])
            for _ in range(8):
                rng.shuffle(diff)
                K=[i for i in range(2*m) if not any((diff>near*R**(-2*i))&(diff<far*R**(-2*i)))]
                assert j in K
                counts['separation scale']+=1
                y=np.flatnonzero(diff<=near*R**(-2*j))
                check('cluster spread',sum(diff[y]),2*m*near*R**(-2*j))
                mask=diff>=far*R**(-2*j)
                assert all(mask[np.setdiff1d(np.arange(2*m-1),y)])
    print('Common scale selection passed.')
def scales():
    lb=800*log(10.)
    for u in (1.e14,1.e16,1.e21):
        for v in (log(2),u,10*u,1.e4*u):
            s=-u-v
            N=(log(1.e11)-s)*2/3
            for m in [1,7,int(.5e-6*N/lb)]:
                check('separation possible',20000*m*lb, .01001*N)
                check('eligible energy ratios',20000*m*lb+2*log(pi)+log(4*m)+10*log(10),2*N)
                check('expensive lattice',80000*m*m+4*m,1.e5*m*m)
                check('modified step power',40000*m*m+2*m,5.e4*m*m)
                check('small product error',2*m*lb,1.000001e-6*N)
                check('mass transfer',16000*m*lb,20000*m*lb)
                check('near shift',log(100*m*32)+4*m*lb,100*m*lb)
                check('center error',log(1.e28)+log(2*m)+4*m*lb,N/10000)
                check('TE tilt',log(1.e160),u)
                # Compare after extracting the large factor from s.
                if v<=u:
                    check('dilute cost',log(1.e35)+2*m*lb+v/3,2*u/3)
    check('width prefactor',1.e-17,pi**2/(64*1.e11**(4/3)))
    check('grid size',1.e-30,1.e-12*1.e-17)
    check('distorted grid padding',8/(2*pi*1.e45),1.e-5*1.e-30)
    check('midgap conversion',1.,sqrt(2/(1+.5)))
    print('All logarithmic size comparisons passed.')
if __name__=='__main__':
    reciprocal()
    moments()
    schur()
    coatings()
    grouping()
    scales()
    for key in sorted(counts):
        print('%-28s %5d tests, peak ratio %.7g'%(key,counts[key],peaks[key]))
    print('PASS')

