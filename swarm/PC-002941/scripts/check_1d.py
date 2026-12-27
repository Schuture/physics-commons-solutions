"""Small numerical checks of analytic identities.  No empirical estimates prove the bounds."""
import numpy as np
from scipy.optimize import brentq
from stealth import (rotation,cells,monodromy,C,Ci,J,lattice,structure,cutoff,lie_xuy,
                     Bzero,pY,conjugated,segment,freqs,exp_off,spec)
pi=np.pi
def check(x,lim,label):
    x = float(np.max(abs(x)))
    print(f'{label:<46s} {x:.8g}   (< {lim:.8g})')
    assert x < lim
def sensitivity(a,b,p):
    c=lattice(a)
    h=2.e-6
    z,d=a+h,a-h
    r,l=lattice(z),lattice(d)
    X,U,Y=lie_xuy(a,c,b,p)
    Xr,Ur,Yr=lie_xuy(z,r,b,p)
    Xl,Ul,Yl=lie_xuy(d,l,b,p)
    check((r-l)/(2*h),.32,'simultaneous dc')
    check(X,.095,'|X|')
    check((Xr-Xl)/(2*h),.72,'|dX|')
    check(U,.15,'|U|')
    check((Ur-Ul)/(2*h),5.8,'|dU|')
    check(np.roll(U,-1)-np.exp(2j*p)*(U+X),2.e-12,'first-order cohomology residual')
    check(p*(Yr-Yl)/(2*h)+1j*np.exp(-1j*p),.18,'p dY12 - limiting response')
    # Symmetric difference in strength before differencing the centers.
    W=.002
    def Z(labels):
        c1=lattice(labels)
        M=conjugated(labels,c1,b,p,W)+conjugated(labels,c1,b,p,-W)
        return (np.diag(np.exp([-1j*p,1j*p]))@M*.5-np.eye(2))*(p/W**2)
    V=Z(a)
    check(V[:,0,1]-p*Y,1.e-5,'conjugated pZ12 vs cumulative-square')
    check(V[:,0,0].real,1.e-5,'conjugated pZ11 real part')
    T=(Z(z)-Z(d))/(2*h)
    check(T[:,0,0].imag+1,.5,'p d Im Z11 + 1')
    check(T[:,0,1]+1j*np.exp(-1j*p),.18,'p d Z12 - limiting response')
    check(2*pY(a,c,b,0)/1j-Bzero(a,c,b),1.e-12,'closed form for integrated cumulative square')

def root_of_trace(a,b,contrast,point_strength,j):
    n=a.size
    c=lattice(a)
    w=lambda x:point_strength if b==0 else -b*contrast*x
    def disc(x):
        return np.trace(monodromy(cells(a,c,b,x,w(x)))).real
    bar=1.+2*b*contrast
    shift=2*point_strength if b==0 else 0.
    lo=shift+((j*pi/n)**2)/bar
    hi=shift+(((j+1)*pi/n)**2)/bar
    return brentq(disc,lo,hi,xtol=5.e-16,rtol=1.e-15)

def transversality(a,b,contrast,point_strength):
    n=len(a); s=2.e-5
    print('test trace-zero twist, b, contrast, point W',b,contrast,point_strength)
    for j in [0,1,4,8]:
        def ev(lab):return root_of_trace(lab,b,contrast,point_strength,j)
        x=ev(a)
        W=point_strength if b==0 else -b*contrast*x
        p=np.sqrt(x-2*W)
        c=lattice(a)
        M=cells(a,c,b,x,W,p)
        eig,ve=np.linalg.eig(monodromy(M))
        v=ve[:,np.argmax(eig.imag)]
        V=[]
        for m in M:
            V.append(v);v=m@v
        V=(Ci@np.stack(V).T)
        cross=np.vdot(V[0],V[1])
        eps=W*W/p
        scaled=(ev(a+s)-ev(a-s))/(2*s*W**2)
        print(f'  p={p:.6g}, E_derivative/W²={scaled:.8g}, twist cross={abs(cross)/np.linalg.norm(V)**2:.5g}, eps/p={eps/p:.4g}')
        assert scaled>.05 and abs(cross)/np.linalg.norm(V)**2<.1

def support_test(b,contrast,W):
    # Compare a one-label derivative of the relative scattering matrix against
    # the folded-frequency formula using a period long relative to the defect.
    s=np.sqrt(2)/100
    def m(E,s,c=0.):
        return cells(s,c,b,E,W if b==0 else -E*b*contrast).real
    n=768; arr=np.full(n,s)
    print('one-defect derivative in bands, b, contrast, point W',b,contrast,W)
    for k in [.29,.8,1.49,2.3,3.37,4.62,5.97]:
        E=k*k
        M=m(E,s);D=M[0,0];B=M[0,1];A=M[1,0]
        if abs(D)>=1:continue
        mu=np.sqrt(-A/B)
        theta=np.angle(D+1j*mu*B)
        t=np.angle(np.exp(2j*theta))
        P=np.array([[1.,1.],[1j*mu,-1j*mu]])
        Pi=np.linalg.inv(P)
        h=1.e-6
        u=np.zeros(n);u[0]=h
        dc=(lattice(arr+u)-lattice(arr-u))/(2*h)
        q=np.arange(n);q[q>n//2]-=n
        cnum=np.dot(dc,np.exp(-1j*t*q))
        chi=float(cutoff(np.array([t]))[0])
        cstar=1j*chi*np.sin(t*s)/(1+chi*(np.cos(t*s)-1.))
        ds=(m(E,s+h)-m(E,s-h))/(2*h)
        dM=(cells(arr+u,h*dc,b,E,W if b==0 else -E*b*contrast)-
            cells(arr-u,-h*dc,b,E,W if b==0 else -E*b*contrast))/(2*h)
        out=np.dot((Pi@dM@P)[:,0,1],np.exp(-1j*t*q))
        rhs=-(1j/2)*(mu*ds[0,1]+ds[1,0]/mu)-(E*B+A)*cstar
        print(f'  k={k:.3f} t={t: .5f} |dc error|={abs(cnum-cstar):.3g} |off|={abs(out):.8g} |off error|={abs(out-rhs):.3g}')
        assert abs(cnum-cstar)<2.e-7 and abs(out-rhs)<1.e-6
    # First two edges, the multipliers go round simple branch points.
    ks=np.linspace(0,3.9,501)
    band=m(ks**2,s)
    d=band[:,0,0]
    print('  D endpoints (squared frequencies)')
    for sig in (1.,-1.):
        if sig==1 and b!=0:
            z=0.
        else:
            i=np.where((d[:-1]-sig)*(d[1:]-sig)<=0)[0][0]
            z=brentq(lambda x:m(x,s)[0,0]-sig,ks[i]**2,ks[i+1]**2)
        h=1.e-5
        slope=(m(z+h,s)[0,0]-m(z-h,s)[0,0])/(2*h)
        print(f'     D={sig}, E={z:.9g}, derivative={slope:.9g}')
        assert abs(slope)>1.e-5

def check_damping(a,b,contrast):
    # Weyl slopes of the repeated realization. Compare the two expressions for
    # the growth exponent, test the positivity inequality in the Kotani argument.
    c=lattice(a)
    for eta in (2.e-2,2.e-3,2.e-4):
        z=.108+1j*eta
        def segments(z):
            for t,h in zip(a,c):
                yield z, .5+h-t-b/2,1.
                yield z*(1+contrast),b,1+contrast
                yield z,2*t-b,1.
                yield z*(1+contrast),b,1+contrast
                yield z,.5-h-t-b/2,1.
        T=monodromy(cells(a,c,b,z,-b*contrast*z))
        eig,vec=np.linalg.eig(T);ij=np.argsort(abs(eig))
        v=vec[:,ij]
        gamma=np.log(abs(eig[ij[1]]))/len(a)
        u,w=np.polynomial.legendre.leggauss(8)
        G=0j; H=0.; minimum=np.inf
        for z1,L,weight in segments(z):
            y=segment(z1,L*(1+u)/2)@v
            m=(y[:,1,:]/y[:,0,:])*np.array([1.,-1.])
            g=-1/np.sum(m,axis=1)
            h=.25*np.sum(1./m.imag,axis=1)
            minimum=min(minimum,np.min(h-g.imag))
            H+=L*weight*w@h/2
            G+=L*weight*w@g/2
            v=segment(z1,L)@v
        def growth(t):
            M=monodromy(cells(a,c,b,t,-b*contrast*t))
            return np.log(max(abs(np.linalg.eigvals(M))))/len(a)
        step=eta*1.e-4
        diff=(growth(z+1j*step)-growth(z-1j*step))/(2*step)
        G/=len(a);H/=len(a)
        print(f'  eta={eta:.3g} gamma/eta={gamma/eta:.8g} H={H:.8g} Im G={G.imag:.8g} dgamma={diff:.8g} min(H-ImG)={minimum:.3g}')
        assert abs(gamma/eta-H)<2.e-7 and abs(diff-G.imag)<2.e-7 and minimum>=-1.e-12
def main():
    rng=np.random.default_rng(2941)
    a=rng.uniform(.01,.02,128)
    c,it,err=lattice(a,return_info=True)
    print('N, fixed point iterations, last difference',len(c),it,err)
    check(c,.005,'maximum center correction')
    check(structure(a,c,range(1,21))/len(c),1.e-12,'direct Fourier amplitude per cell, 0<q<1')
    # Jacobian norm of the center map and of the pY coefficient
    eps=2.e-6
    for p in [pi*11/len(c),.491]:
        t=[]
        for j in range(len(c)):
            u=np.zeros_like(a);u[j]=eps
            hi,lo=lattice(a+u),lattice(a-u)
            Bp=pY(a+u,hi,.01,p)
            Bm=pY(a-u,lo,.01,p)
            t.append([(hi-lo)/(2*eps),(Bp-Bm)/(2*eps)+(1j*np.exp(-1j*p)/eps)*u])
        T=np.stack(t)
        check(np.sum(abs(T[:,0]),axis=0),.32,'center map row sum')
        check(np.sum(abs(T[:,1]),axis=0),.18,'coefficient derivative error row sum')
    for b in (0.,.01):
        for p in (.024,pi*11/len(c),.491):
            print('b,p',b,p)
            sensitivity(a,b,p)
    transversality(a[:64],0.,0.,.003)
    transversality(a[:64],.01,2.,0.)
    support_test(0.,0.,.01)
    support_test(.01,3.,0.)
    print('damped-growth and reflectionless inequalities')
    check_damping(a[:19],.01,8.)
    print('All small tests passed.')
if __name__=='__main__':main()
