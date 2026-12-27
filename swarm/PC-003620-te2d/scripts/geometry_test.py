"""Numerical checks for lower.md. Test small polygons and large-N local rows."""
import math
import numpy as np
import mpmath as mp
from angular_test import data,circ
rng=np.random.default_rng(752042)
tau=2*np.pi
def angles(n):
    s=np.arange(2*n)
    return np.exp(1j*s*np.pi/n)
def sample(n):
    t,v,w,_=data(n)
    h=np.pi/n
    rr=np.sqrt(1+.259*h*h)
    G=circ(v)
    TE=circ(w)
    s=np.arange(2*n)
    gamma=1e-10*h*h # deliberately more rounding than in the proof
    z=rr*angles(n)
    Z=(np.rint(z.real/gamma)+1j*np.rint(z.imag/gamma))*gamma
    Z[n:]=-Z[:n]
    signs=rng.choice([-1,1],n)
    signs=np.r_[signs,signs]
    i,j=np.triu_indices(2*n)
    keep=(j-i!=n)
    i,j=i[keep],j[keep]
    coeff=G[i,(j+n)%(2*n)]
    lag=np.minimum(j-i,2*n-j+i)
    c=coeff*signs[i]*signs[j]
    q=Z[i]+Z[j]
    assert np.all(abs(coeff)<=2/(lag+1))
    for X in rng.normal(size=10)+1j*rng.normal(size=10):
        a=signs*np.exp(1j*(X.conjugate()*Z).real)
        raw=np.sum(c*np.exp(1j*(X.conjugate()*q).real))+G[0,0]
        test=.5*a.conj()@G@a-(n-1)*G[0,0]+.5*G[0,n]*np.sum(a*a)
        assert abs(raw-test)<1e-11
    # Shared shifts with the specified phases and exact polarization.
    for x in [0,.01,.24,.49999]:
        xi=x*h*np.exp(1j*tau*rng.random())
        P=Z+xi
        polarization=P/abs(P)
        directed=(polarization.conjugate()[:,None]*polarization).real
        mat=np.diag(signs)@G@np.diag(signs)
        diff=mat*directed-TE*np.outer(signs,signs)
        assert np.max(abs(np.linalg.eigvalsh(diff)))<=4*h
        for k in s:
            row=np.zeros(2*n,dtype=complex)
            shared=(i==k)|(j==k)
            targets=(i[shared]+j[shared]-k+n)%(2*n)
            assert max(abs(P[k]-q[shared]-P[targets]))<1e-12
            row[targets]=c[shared]
            row[k]=G[0,0]
            assert np.allclose(row,mat[k])
    peak=0
    tail=0
    for p in np.r_[0+0j,np.exp(1j*tau*rng.random(20)),(rng.normal(size=100)+1j*rng.normal(size=100))]:
        d=np.abs(abs(p-q)**2-1)/h**2
        ab=np.r_[abs(c),abs(G[0,0])]
        d=np.r_[d,abs(abs(p)**2-1)/h**2]
        for T in np.geomspace(1,1/h**2,15):
            score=ab[d<=T].sum()/(np.log(n)*np.sqrt(T))
            peak=max(peak,score)
            wt=ab/(1+d)
            score=wt[1+d>=T].sum()*np.sqrt(T)/np.log(n)
            tail=max(tail,score)
    assert peak<1000 and tail<2000
    print('N',n,'P real, shared entries passed. Peak normalized mass and tail',round(peak,5),round(tail,5))

def schur():
    peak=0
    for n in [9,13,29]:
        D=rng.normal(size=(n,n))
        M=abs(D+D.T)
        J=1+np.exp(2*rng.normal(size=n))
        B=M/np.sqrt(np.outer(J,J))
        for T in (1.,3.,6.,12.):
            idx=J>=T
            if not np.any(idx): continue
            f=np.max(M[:,idx]@(1/J[idx]))
            g=np.max(M@(1/J))
            peak=max(peak,np.linalg.norm(B[:,idx],ord=2)/np.sqrt(f*g))
        # Schur comparison applied to the vector of commutators.
        angles=rng.uniform(0,1,n)
        phi=np.stack((np.sin(angles),np.cos(angles)),axis=1)
        block=np.vstack([B* (v[None,:]-v[:,None]) for v in phi.T])
        assert np.linalg.norm(block,2)<=np.linalg.norm(B*abs(angles[None,:]-angles[:,None]),2)+1e-10
    print('Schur and localization tests, max Schur ratio',peak)
    assert peak<1

def precise():
    # The local formulas can be checked on finite rows even for very large n.
    mp.mp.dps=60
    n=10**8+1
    h=mp.pi/n
    k=mp.mpf(259)/1000
    r=mp.sqrt(1+k*h*h)
    gamma=mp.mpf('1e-12')*h*h
    def round_vertex(z):
        return gamma*mp.mpc(mp.nint(z.real/gamma),mp.nint(z.imag/gamma))
    def V(j): return r*mp.exp(1j*h*int(j))
    def u(j): return round_vertex(V(j))
    def d(z):return (abs(z)**2-1)/h**2
    def dot(a,b): return mp.re(mp.conj(a)*b)
    worst=disp=alignment=0
    for case in range(600):
        j=int(rng.integers(2*n))
        x=rng.uniform(-.500001,.500001)
        i,l=map(int,rng.choice(np.r_[np.arange(-8,0),np.arange(1,9)],2,replace=False))
        if (i-l)%2==0: continue
        rad=rng.uniform(-2,2)
        xi=h*mp.exp(1j*h*j)*mp.mpc(h*rad,x)
        p=u(j)+xi
        assert abs(d(p)-d(V(j)+xi))<4e-12
        q=u(j+i)+u(j+l)
        pp=p-q
        j1=(j+n+i+l)%(2*n)
        xi1=pp-u(j1)
        p2=u(j1)-u(j1-l)-u(j1-i)+xi1
        assert abs(p2-p)<1e-50
        delta=xi1-xi
        assert abs(delta)<=2*abs(i*l)*h*h
        disp=max(float(abs(delta)/(abs(i*l)*h*h)),disp)
        D=d(V(j)+xi)
        D1=d(V(j1)+xi1)
        x0=abs(xi)/h
        a=1 if x>=0 else -1
        predicted=2*k+2*(x0-a*i)*(x0-a*l)
        err=abs(D+D1-predicted)
        worst=max(worst,float(err))
        assert err<1e-5
        S=max(1,abs(d(p)),abs(d(pp)))
        assert abs(mp.cos((i-l)*h/2)*i*l)<=200*S
        alignment=max(alignment,float(abs(dot(p/abs(p),V(j)/r)-1)))
    print('large N local rows, max energy-sum error',worst,'max displacement ratio',disp,'unit direction defect',alignment)

def classification():
    # Use floating-point rounding, small rows of all possible short/long chords.
    cnt=shared=short=0
    peak=0
    for n in [65,129,257]:
        h=np.pi/n
        E=angles(n)
        r=np.sqrt(1+.259*h**2)
        z=E*r
        i,l=np.triu_indices(2*n)
        use=(l-i!=n)
        i,l=i[use],l[use]
        q=z[i]+z[l]
        for _ in range(15):
            j=int(rng.integers(2*n))
            x=rng.uniform(-.5,.5)
            p=E[j]*np.exp(1j*x*h)*(1+rng.uniform(-.2,.2)*h*h)
            labels=np.where(abs(p-z)<=.500001*h)[0]
            assert len(labels)<=2
            pp=p-q
            keep=abs(abs(pp)**2-1)<=2*h*h
            a,b=i[keep],l[keep]
            u=(a-j+n-1)%(2*n)-n+1
            v=(b-j+n-1)%(2*n)-n+1
            m=np.minimum(b-a,2*n-b+a)
            score=abs(np.cos((u-v)*h/2)*u*v)/2
            assert score.max()<200
            cnt+=len(m)
            shared+=np.sum(u*v==0)
            special=(abs(np.cos((u-v)*h/2))<.25)&(u*v!=0)
            short+=special.sum()
            if np.any(special):
                assert np.all(((n-m)*np.minimum(abs(u),abs(v)))[special]<600*2)
            peak=max(peak,score.max())
    print('classified low pairs',cnt,'shared',shared,'short nonshared',short,'peak geometric ratio',peak)
def param():
    L=1e8
    assert 80*np.log(10)+100*np.log(L)-L/80 < -50*np.log(10)
    print('log upper bound on error hierarchy at L=1e8',80*np.log(10)+100*np.log(L)-L/80)

if __name__=='__main__':
    for n in [9,17,33,65,129]:sample(n)
    classification(); precise(); schur(); param()
