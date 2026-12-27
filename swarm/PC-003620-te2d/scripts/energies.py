"""Finite-dimensional checks for counting optimal gaps across energies.
No numerical sample enters the analytic proof.
"""
from math import sqrt,log2,pi,ceil
from itertools import product
import numpy as np
import scipy.linalg as la
from strip_assembly import stats,test,equal
rng=np.random.default_rng(80647285)

def mask(x):
    # A nonnegative contraction, one on [-3,3], supported in [-13,13].
    return np.maximum(0.,np.minimum(1.,(13.-abs(x))/10))

def block():
    p1,p2=7,9
    p=.2+rng.uniform(-.02,.02,p1)
    q=-.2+rng.uniform(-.02,.02,p2)
    n=p1*p2
    def v():
        x=rng.normal(size=(p1+p2,p1+p2))+1j*rng.normal(size=(p1+p2,p1+p2))
        x=x+x.conj().T
        return x/max(abs(la.eigvalsh(x)))
    def g(p,s):
        return (2*np.sqrt(1-p*p/(1+s)))**-.5
    def form(p,z,V,sg,s,e):
        G=g(p,s)
        D=z-sg*np.sqrt(1+s-p*p)
        return np.diag(D)-sg*e*sqrt(1+s)*(V*np.outer(G,G))
    def gen(A,B):
        return np.kron(np.eye(p2),A)-np.kron(B.T,np.eye(p1))
    def vector(X):
        return X.ravel(order='F')
    vref=1./(2*np.sqrt(1-p*p))
    wref=1./(2*np.sqrt(1-q*q))
    C=vector(vref[:,None]+wref[None,:])
    assert min(C)>=1 and max(C)<2
    for trial in range(8):
        e=10**rng.uniform(-6,-3)
        F=5*e**(2/3)
        V=v()
        Z=np.sqrt(1-p*p)+rng.uniform(0.,3*e,p1)
        W=-np.sqrt(1-q*q)+rng.uniform(-3*e,0.,p2)
        def setup(s):
            A=form(p,Z,V[:p1,:p1],1,s,e)
            B=form(q,W,V[p1:,p1:],-1,s,e)
            X=(abs(p[:,None]+q[None,:])<=max(.01,2*F))*V[:p1,p1:]*np.outer(g(p,s),g(q,s))
            D=gen(A,B)
            return A,B,X,D
        A,B,X0,D0=setup(0)
        Di=D0/np.sqrt(np.outer(C,C))
        d,f=la.eigh(Di)
        x0=vector(X0)
        xref=f.conj().T@(x0/np.sqrt(C))
        w=e**(4/3)
        mus=np.arange(21)*w
        ytotal=np.zeros(n)
        ztotal=0
        for s in mus:
            A,B,X,D=setup(s)
            test('Taylor in generators',la.norm(D-D0+np.diag(s*C),2),10*(s*s+e*s),1.e-13)
            test('signal variation',la.norm(X-X0),8*s*la.norm(X0))
            k,U=la.eigh(D)
            Psi=mask(k/F**2)
            Y=U@(Psi*(U.conj().T@x0))
            Y1=U@(Psi*(U.conj().T@vector(X)))
            test('same input after filtering',la.norm(Y1-Y),la.norm(X-X0))
            a,L=la.eigh(A); b,R=la.eigh(B)
            cross=L.conj().T@X@R
            msk=mask((a[:,None]-b)/F**2)
            direct=L@(msk*cross)@R.conj().T
            equal('kernel functional calculus',Y1,vector(direct))
            hit=(abs(a[:,None])<=F**2)&(abs(b[None,:])<=F**2)
            test('pass band identity',np.max(abs((1-msk)*cross*hit)),1.e-12)
            t0=.71/max(e,1.e-6)
            Yt=U@(np.exp(1j*t0*k)*(U.conj().T@vector(X)))
            direct=la.expm(1j*t0*A)@X@la.expm(-1j*t0*B)
            equal('time conjugation',Yt,vector(direct))
            test('positive filter',la.norm(Y)**2,np.vdot(x0,Y).real)
            test('filtered support inequality',la.norm(D@Y),13*F**2*la.norm(Y))
            Yb=np.sqrt(C)*Y
            res=(Di-s*np.eye(n))@Yb
            test('positive pencil change',la.norm(res),16*F**2*la.norm(Y))
            m=(1+((d-s)/F**2)**2)**-1
            test('weighted residual',la.norm((f.conj().T@Yb)/np.sqrt(m)),20*la.norm(Y))
            test('single-energy domination',la.norm(Y),20*la.norm(np.sqrt(m)*xref))
            ytotal+=m
            ztotal+=la.norm(Y)**2
        test('sum of spectral costs',ztotal,400*(1+8*F**2/w)*la.norm(x0)**2)
        test('separated centers',np.max(ytotal),1+8*F**2/w)
    print('Common transverse interval and kernel matrices passed.')

def summation():
    for ratio in [.01,.3,.7,2,10,30,500]:
        pts=np.cumsum(rng.uniform(1,1.25,100001))/ratio
        for x in rng.uniform(pts[0],pts[-1],100):
            m=np.sum(1/(1+(pts-x)**2))
            test('sum of translated weights',m,2+8*ratio)
    for r in [.001,.01,.03,1.e-8]:
        assert (2-r)*sqrt(1+8*r)>2+r
    for le in [2.e6,3.e6,1.e9]:
        for l in np.linspace(0,le/12,13):
            # log2 values of all scales
            t=-14-l-4*le/3
            F=1000-2*le/3+2*l
            D=4000-le+2*l
            assert max(t,F,D)<-100
            assert 2*F-D+2*l<=-1999 and 2*D<=t-100
            assert D+2*l<-1901 and -le-D+2*l<-2001
            assert 155-2*le-1.2*t-.6*F<-20
            assert 155-2*le-1.4*t<-20
            assert 30-3800-4*l-2*le+F-2*t<-100
            assert 80+8-2*le+F-2*t-4*l<1200
            assert 55-3*le+log2(2+le)-2*t<-30
    # Test the optimized averaging time, every step of both sums.
    for M in 2.**np.arange(-130.,-9.,4.):
        for phi in 2.**np.arange(.5*log2(M)+1.,-3.):
            R=phi/sqrt(M)
            T=.25*R**(-.4)/M
            test('short enough time',M*T,.25)
            t1=M**(-.2)*phi**(-.6)
            test('squared cost time',1/(T*M*phi),4*t1)
            test('trace cost time',T**.25/sqrt(phi),t1)
            test('large angle cost',sqrt(T*phi),M**(-.4)*phi**.3)
            test('optimized logarithm',(1+log2(1+T*phi**2))/phi,16*t1)
            h=2.**-24*phi
            U=T*2.**-np.arange(1000)
            # Evaluate the three sums separately in a stable order.
            u=np.minimum(sqrt(phi),1/np.sqrt(U*h))
            terms=(U**.75+np.sqrt(U/h)+h*U)*u
            rhs=8*T**.25/sqrt(h)+4*sqrt(h*T)+(5+log2(1+T*phi*h))/h
            test('optimized subdivision',terms.sum(),rhs)
    j=np.arange(5000.)
    test('large angles dyadic sum',np.sum((1+j)*2**(-j/10)),2.**10)
    test('signal dyadic sum',np.sum((1+j)*2**(-j/6)),2.**7)
    for _ in range(300):
        m=29
        V=rng.normal(size=(m,m)); V=(V+V.T)/2; V/=la.norm(V,2)
        M=rng.uniform(.01,.1)
        h=rng.uniform(.005,.01)
        b=10.
        d=rng.normal(size=m)
        d[10:]=rng.choice([-1,1],m-10)*(b+rng.uniform(0,.1,m-10))
        l,U=la.eigh(np.diag(d)+h*V)
        test('far frequencies',la.norm(U[10:,abs(l)<M]),sqrt(m)*(M+h)/b)
        if np.sum(abs(l)<M):test('far signal norm',la.norm(U[10:,abs(l)<M],2),(M+h)/b)
    for d0 in [1.e-4,1.e-3,1.e-6]:
        j=np.arange(-200.,201.)
        for r0 in np.linspace(2-20*d0,2+20*d0,60):
            hits=abs(r0*(1+d0)**(-j/2)-2)<=20*d0
            test('cluster overlap',hits.sum(),128)
    print('Annular separation, scale and power inequalities passed.')

def improved():
    # log2 checks for the 18/5 exponent
    from fractions import Fraction as Q
    assert Q(1,7)+Q(5,7)*Q(2,3)*Q(3,2)==Q(6,7) # time and width powers before substitution
    assert Q(1,7)*Q(4,3)+Q(5,7)*Q(2,3)==Q(2,3)
    assert Q(1,7)-Q(5,7)*Q(8,5)==-1
    assert Q(10,7)*(Q(4,3)+Q(1,20))==Q(2)-Q(1,42)
    assert Q(1,7)-Q(5,7)*Q(1,12)==Q(1,12)
    for le in (2.e6,3.e6,1.e9):
        for l in np.linspace(0,le/20,13):
            t=-14-l-4*le/3; F=1000-2*le/3+1.6*l
            D=4000-le+2*l
            assert max(t,F,D)<-100 and 2*F-D+2*l<-1999
            assert 2*D<=t-100 and D+2*l<-1901 and -le-D+2*l<-2001
            assert 200-2*le-(8*t+5*F)/7<-20
            assert 200-2*le-10*t/7<-20
            assert 30-3800-4*l-2*le+F-2*t<-100
            assert 88-2*le+F-2*t-3.6*l<1200
            assert 55-3*le+log2(2+le)-2*t<-30
        assert 682+4*log2(le+1)-.6*le/20<1200
        assert 214+.5*log2(le+1)-le/6<=-le/20
    for M in 2.**np.arange(-140.,-9.,4.):
        for phi in 2.**np.arange(.5*log2(M)+1.,-3.):
            R=phi/sqrt(M)
            T=.25*R**(-2/7)/M
            test('new time admissible',max(1/T,4*T*M),1)
            val=M**(-1/7)*phi**(-5/7)
            test('new squared time',1/(T*M*phi),4*val)
            test('new trace time',T**(1/6)*phi**(-2/3),val)
            test('new large band term',sqrt(T*phi),M**(-3/7)*phi**(5/14))
            test('new log term',(1+log2(1+T*phi**2))/phi,16*val)
            h=2.**-24*phi
            S=T*2.**-np.arange(900)
            n=np.maximum(1,np.ceil((h*np.sqrt(S))**(2/3)))
            A=S**.75*n**(-.25)+np.sqrt(S*n/h)
            B=S**(2/3)*h**(-1/6)+np.sqrt(S/h)
            test('balanced step count',np.max(A/B),4)
            terms=(B+h*S)*np.minimum(sqrt(phi),1/np.sqrt(S*h))
            test('new dyadic sum',terms.sum(),
                16*T**(1/6)*h**(-2/3)+4*sqrt(h*T)+(5+log2(1+T*phi*h))/h)
    j=np.arange(5000.)
    test('new time window sum',np.sum((1+j)*2**(-j/12)),2.**10)
    test('new energy sum',np.sum((1+j)*2**(-j/12)),2.**9)
    # Rectangular injection with exactly matching free dispersion
    # on its support. The two evolutions have different potentials.
    def exp_error(d,V,eps,L,n):
        freq=np.subtract.outer(d,d)
        tau=L/n
        phase=np.exp(-1j*tau*d)
        B=tau*V*np.exp(.5j*tau*freq)*np.sinc(.5*tau*freq/pi)
        Z=phase[:,None]*la.expm(-1j*eps*B)
        H=np.diag(d)+eps*V
        exact=la.expm(-1j*L*H)
        ap=np.linalg.matrix_power(Z,n)
        test('power trace estimate',la.norm(exact-ap,'nuc'),n*la.norm(la.expm(-1j*tau*H)-Z,'nuc'),1.e-10)
        test('square from trace power',la.norm(exact-ap)**2,2*la.norm(exact-ap,'nuc'))
        return B,ap,exact
    def potential(m):
        a=rng.normal(size=(m,m))+1j*rng.normal(size=(m,m))
        a+=a.conj().T
        return a/la.norm(a,2)
    for m in (5,13):
        theta=np.arange(m)*.26
        J=np.vstack([np.diag(np.cos(theta)),np.diag(np.sin(theta))])
        d=rng.normal(size=m)
        g=np.tile(d,2)
        A=potential(m); B=potential(2*m)
        eps=.03
        for S in [.3,1.,8.,30.,125.,810.]:
            for n in [1,5,17,ceil((.2*sqrt(S))**(2/3))]:
                X,W,E=exp_error(d,A,eps,S,n)
                Y,U,D=exp_error(g,B,eps,S,n)
                test('intertwining of powers',la.norm(U@J-J@W),eps*n*la.norm(Y@J-J@X))
                test('intertwining of groups',la.norm(D@J-J@E),
                     eps*n*la.norm(Y@J-J@X)+la.norm(D-U)+la.norm(W-E))
    print('Time subdivision tests and exponent 18/5 passed.')

if __name__=='__main__':
    summation()
    improved()
    block()
    for k,(n,y) in sorted(stats.items()):
        print('%-36s %7d tests, maximum ratio %.6g'%(k,n,y))
    print('PASS')

