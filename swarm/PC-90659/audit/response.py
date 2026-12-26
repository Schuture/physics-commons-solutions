"""Deterministic numerical audits of the pressure integrals. No rigorous quadrature claims.
Cyclic frequencies in the small matrix examples include the contact.
"""
from math import pi,sqrt,log
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import expit
from graph import close
rng=np.random.default_rng(28122609)
def analog():
    # Antiperiodic series test on small momentum chain. Exact discrete
    # all-fermion sums vs the two independent bubble contractions in (T19).
    for n in (8,14,20,28):
        beta=5.
        dt=beta/n
        t=(2*np.arange(n)+1)*pi/beta
        s=(np.fft.fftfreq(n)*n)*2*pi/beta
        p=.43*np.arange(-3,4)
        E=(p*p-1)*.5
        nsp=len(p)
        a=1-dt*E
        m=expit(n*np.log(a))
        G=dt/(np.exp(1j*t[None,:]*dt)-a[:,None])
        msk=np.arange(nsp)
        def v(i):
            return .12/(1.+i*i)*(np.abs(i)>0)
        j=np.arange(n)
        tot,independent,cont=0.,0.,0.
        values=[]
        for q in range(1,nsp):
            i=msk[:-q]
            y=i+q
            kernel=np.array([(G[i]*G[y][:,(j+u)%n]).sum(1)/beta for u in range(n)])
            s0=-2*np.sum(kernel,1)
            close(s0.imag,0)
            V=v(q)
            assert np.min((1+V*s0).real)>0
            W=V/(1+V*s0)
            values.append(np.max(abs(W/V)))
            ordinary=(m[i]-m[y])
            K=v(i[:,None]-i[None,:])
            Q=np.einsum('ij,ti,tj->t',K,kernel,kernel)
            independent+=np.sum(Q*(V-W))/beta
            cont+=np.sum(Q*V)/beta
            # hold all three successive frequencies independent
            for u in range(n):
                mat=(j[:,None]+u)%n
                mid=(mat+j[None,:])%n
                xx=0.
                for b,c in zip(*np.nonzero(K)):
                    P=i[b];R=i[c]
                    xx+=K[b,c]*np.sum(G[P,j[:,None]]*G[P+q,mat]*G[R,(j[:,None]+j[None,:])%n]*G[R+q,mid])/beta**2
                close(xx,Q[u])
                tot+=(V-W[u])*xx/beta
        close(tot,independent)
        print("crossed discrete contraction n, real v,v (one orientation), real v,u, max w/v",n,cont.real,tot.real,max(values))

def sig(p,g):
    p=np.asarray(p)
    with np.errstate(divide="ignore",invalid="ignore"):
        x=(1-p*p)/(2*p)*np.log(abs((1+p)/(1-p)))
    return -g/pi*(1+np.where(p==1,0.,np.where(p==0,1.,x)))
def en(p,g):
    return (1-g**1.01)*(p*p-1)*.5+sig(p,g)-sig(1.,g)
def grid(x,y,n):
    t,w=leggauss(n)
    return x+(y-x)*(t+1)/2,(y-x)*w/2
def multi(bounds,n):
    pts=sorted(set(bounds))
    z=[grid(x,y,n) for x,y in zip(pts,pts[1:]) if y>x]
    return np.concatenate(z,axis=1)
def t8():
    # Positive thermal response computed by symmetric signed kinetic energies.
    # p radial and polar cosine. Adaptive breaks at both Fermi surfaces.
    for g in [.03,.007,.0018]:
        b=g**1.5
        worst=0.
        ratio=0.
        cases=0
        for q in (g,g**.51,sqrt(g),.1,.5,1.9,2.,2.1,5.,20.):
            radii=[0.,1.,abs(1-q),1+q,2.+q]
            ext=[a+i*b for a in radii[1:-1] for i in (-24,-5,-1,1,5,24) if a+i*b>0]
            p,pw=multi(radii+ext,10)
            D=[];wt=[];A=[];Y=[]
            for r,w in zip(p,pw):
                mu0=(1.-r*r-q*q)/(2.*r*q)
                cuts=[-1.,1.]
                for j in (-20,-4,-1,0,1,4,20):
                    u=mu0+j*b/(r*q)
                    if -1<u<1:cuts.append(u)
                mu,mw=multi(cuts,8)
                j=np.sqrt(r*r+q*q+2*r*q*mu)
                x,y=en(r,g),en(j,g)
                gap=y-x
                f=expit(-x/b)-expit(-y/b)
                D.extend(gap)
                wt.extend(mw*w*r*r/(2*pi**2))
                A.extend(f)
                Y.extend([abs(x)]*len(mu))
            D,A,wt,Y=map(np.array,(D,A,wt,Y))
            x=np.divide(A,D,out=expit(-Y/b)*expit(Y/b)/b,where=np.abs(D)>1.e-12*b)
            assert min(x)>-1.e-8
            v=4*pi*g*np.exp(-q*q*g**1.36/4)/q**2
            for t in [0,2*pi*b,q/3,q,q**2,10.,100.]:
                chi=wt@(x if t==0 else A*D/(D*D+t*t))
                dom=q*q/((q**2 if q<=5 else q**4)+t*t)
                worst=max(worst,chi/dom)
                assert 0<=chi<=dom*4
                u=v*(v*chi)/(1+v*chi)
                bound=g*g/(q*q*((g+q*q if q<=5 else q**4)+t*t))
                ratio=max(ratio,u/bound)
                assert 0<=u<=100*bound
                cases+=1
        print("thermal response g, cases, largest T8,T13 ratios",g,cases,worst,ratio)
def t15():
    # Angular sums with a radial majorant in T13 and continuum resolvent
    # at true half-odd Matsubara points. Kernel tails truncated symmetrically.
    for g in [.04,.01,.0025]:
        H=sqrt(g)
        theta=g**1.5
        z=1+abs(log(g))
        r,wr=multi([g**.51,H,min(2*H,1),min(4*H,1),.8,1.],12)
        mask=(r>=g**.51)&(r<=1.)
        r,wr=r[mask],wr[mask]
        cos,cw=grid(-1.,1.,100)
        s=2*pi*theta*np.arange(-128,129)
        tot=0;worst=0.; biggest=0.
        for p in (.5,.94,1.-theta,1.,1.+theta,1.2):
            rj=np.sqrt(p*p+r[:,None]**2+2*p*r[:,None]*cos)
            E=en(rj,g)
            num=theta*wr[:,None]*g**2/(g+r[:,None]**2+s*s)
            for k in (0,1,5,60,150):
                t=pi*theta*(2*k+1)
                D=max(theta,abs(p*p-1)*.5,t)
                G=1/(E[:,:,None]+1j*(s+t))
                Q=np.einsum('a,baq,bq->',cw,G,num)*.5
                val=abs(Q)
                dom=g**1.5*sqrt(min(D/H,H/D))+g**1.75*z
                worst=max(worst,val/dom)
                assert val<=10*dom
                # pairing inequality from T15 at the actual denominators
                a=1/G
                b=1/G[:,::-1,::-1]
                m=np.sqrt(abs(a+b))*(abs(a)**(-1.5)+abs(b)**(-1.5))
                assert np.all(abs(1/a+1/b)<=m+1e-9)
                if D<=H:
                    ratio=np.max(abs(a+b)/(D+r[:,None,None]**2+g*z*r[:,None,None]))
                    biggest=max(biggest,ratio)
                    assert ratio<10
                tot+=1
        print("T15 paired kernel g, cases, max angular and denominator ratios",g,tot,worst,biggest)
if __name__=="__main__":
    analog()
    t8()
    t15()

