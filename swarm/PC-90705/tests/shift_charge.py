"""Spectral phase, interpolation and open-interval localization. Numerical checks."""
from spin import *
from stress import currents
from auxiliary import loc,site,quotient
from numpy.polynomial.chebyshev import chebvander,chebval
from numpy.polynomial.legendre import leggauss

def logder(n,z):
    m=np.eye(2).reshape(2,2,1,1)
    d=0*m
    for i in range(n):
        def mul(a,l):
            l=l.reshape(2,2,2,2).transpose(0,2,1,3)
            return np.einsum('abij,bckl->acikjl',a,l).reshape(2,2,2**(i+1),2**(i+1))
        d=mul(d,loc(z))+mul(m,loc(1)-loc(0))
        m=mul(m,loc(z))
    return (d[0,0]+d[1,1])@np.linalg.inv(m[0,0]+m[1,1])

def spectrum(n):
    b,h,j,t=currents(n)
    s=marshall(n)
    cur=sum(j).toarray()
    cur=s[:,None]*cur*s[None,:]
    step=1.e-4
    fd=(logder(n,step)-logder(n,-step))/(2*step)
    err=opnorm(fd+n*np.eye(1<<n)+4j*cur)
    assert err<2.e-6
    sh=T(n,0)
    # Joint eigenbasis selected by energy, current and momentum
    ham=s[:,None]*H(n).toarray()*s[None,:]
    val,u=np.linalg.eigh(ham+.00167*cur+.001j*(sh-sh.T)+.0003*(sh+sh.T))
    levels=(u.conj()*(ham@u)).sum(axis=0).real
    q=(u.conj()*(cur@u)).sum(axis=0).real
    phase=(u.conj()*(sh@u)).sum(axis=0)
    assert np.max(abs(abs(phase)-1))<1.e-10
    # At a small size directly verify the argument integral for non-real momenta.
    k=np.flatnonzero((abs(phase.imag)>.001)&(abs(q)>.01))
    i=k[levels[k].argmin()]
    phi=u[:,i]
    assert abs(np.linalg.norm(cur@phi-q[i]*phi))<1.e-9
    # Compute the eigenvalue polynomial via the Chebyshev samples
    a=np.cos(np.pi*(np.arange(n+1)+.5)/(n+1))
    vals=[np.vdot(phi,T(n,(x+1)/2)@phi) for x in a]
    coef=np.linalg.solve(chebvander(a,n),vals)
    x,w=leggauss(160)
    dp=2*chebval(x,np.polynomial.chebyshev.chebder(coef))
    ele=chebval(x,coef)
    direct=-w@((dp/ele).imag)/2.
    assert np.max(abs(ele))>1.e-6
    assert abs(np.exp(1j*direct)-phase[i]**2)<1.e-9
    assert np.linalg.norm(sh@sh@phi-phase[i]**2*phi)<1.e-9
    print(n,"%.2e %.7f %.7f %.2e"%(err,2*np.angle(phase[i]),2*q[i]/V**2,
          abs(np.exp(1j*direct)-phase[i]**2)))

def interpolation(n,m,precision):
    import mpmath as mp
    # Compute growing-interval moments at extra precision, as their absolute
    # conditioning rapidly worsens. Computation of the weights is by the
    # transpose interpolation problem in normalized Chebyshev coordinates.
    with mp.workdps(precision):
        n=mp.mpf(n)
        L=m+1
        x=[mp.cos(mp.pi*(j+mp.mpf(".5"))/L) for j in range(L)]
        a=n**mp.mpf("1.6")
        b=n**mp.mpf("1.7")
        z=[(a+b)/2+(b-a)*u/2 for u in x]
        h=[mp.acosh(u)/2 for u in z]
        d=[2*(k-mp.mpf(1)/k) for k in range(1,2*L,2)]
        ell=mp.matrix([0]+[(d[j]-d[j-1])/2 for j in range(1,L)])
        def mat(y):
            return mp.matrix([[mp.chebyt(j,u) for j in range(L)] for u in y])
        c=mat(x)
        w=mp.lu_solve(c.T,ell)
        e=mat([(2*u-a-b)/(b-a) for u in x])-mat([(-a-b)/(b-a)]*L)
        weight=mp.lu_solve(c.T,e.T*w)
        for k in range(L): weight[k]/=mp.sinh(h[k])
        moment=mp.matrix([[mp.sinh(k*u) for u in h] for k in range(1,2*L,2)])*weight
        err=max(abs(t) for t in moment-mp.matrix(d))
        total=sum(abs(t) for t in weight)*n**mp.mpf("2.5")
        print("%.1e %2d %4d %.5g %.2e"%(float(n),m,precision,float(total),float(err)))
        assert total<1.e3*L**6 and err<1.e-20

def algebra(m):
    # Well-conditioned independent checks of the polynomial identity.
    M=m+1
    x=np.cos(np.pi*(np.arange(M)+.5)/M)
    z=1.35+.34*x
    h=np.arccosh(z)/2
    inds=2*np.arange(M)+1
    d=2*(inds-1./inds)
    L=np.r_[0.,np.diff(d)/2]
    mat=chebvander(z,m)
    weight=np.linalg.solve(mat.T,L)/np.sinh(h)
    a=np.arange(1,M+1)/(np.exp(inds*2.)-1)
    b=a*.6
    # harmonic strip g=sum sin(m*pi x)(a cosh(m*pi y)+b sinh(m*pi y))
    q=(b*inds)@np.sinh(np.outer(inds,h))
    target=-2*b.sum()
    j=-V**2*(inds**2@b)
    assembled=2*j/(V*V)+q@weight
    assert abs(assembled-target)<1.e-9
    err=np.max(abs(np.sinh(np.outer(inds,h))@weight-d))
    print(m,"%.2e %.2e"%(abs(assembled-target),err))
    assert err<1.e-5

def open_chain(z):
    d=z*quotient(z)/(1-z**2)
    # 2-auxiliary product in invariant-line and quotient basis
    change=np.kron(np.array([[0,1,0,0],[1/np.sqrt(2),0,1/np.sqrt(2),0],
                             [1/np.sqrt(2),0,-1/np.sqrt(2),0],[0,0,0,1]]),np.eye(2))
    mat=change.T@site(z,1)@site(z+1,2)@change/(1-z**2)
    assert opnorm(mat[2:,2:]-d)<1.e-10
    v=np.eye(4).reshape(4,4,1,1)
    maximum=0
    for i in range(6):
        v=np.einsum('abij,bckl->acikjl',v,mat.reshape(4,2,4,2).transpose(0,2,1,3))
        v=v.reshape(4,4,2**(i+1),2**(i+1))
        block=max(opnorm(x) for a in v[1:,1:] for x in a)
        maximum=max(maximum,block/abs(np.tan(z*np.pi/2))**(i+1))
        assert maximum<1+1.e-9
    print(z,"%.8f"%maximum)

def main():
    print("N derivative-error 2*arg(shift) 2J/v^2 argument-integral-error")
    for n in [4,6,8]: spectrum(n)
    print("z  max open-quotient / tangent-power")
    for z in [.2j,.1+.31j,.65j,1j]: open_chain(z)
    print("order corrected-phase-error max-moment-error at moderate interpolation nodes")
    for m in range(1,6): algebra(m)
    print("n order decimal-precision normalized-l1-coefficients raw-moment-residual")
    for u in [(4,2,60),(60,4,60),(10**4,4,90),(10**12,8,240),(10**32,12,800)]: interpolation(*u)
    print("PASS")
if __name__=="__main__": main()
