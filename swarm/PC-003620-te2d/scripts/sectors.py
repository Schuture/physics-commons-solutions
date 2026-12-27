"""Small numerical trials for a whole-circle count using moving sectors.
These are tests of the analytic proof, not part of its certificate.
"""
from math import pi, cos, sin, sqrt, log2
from itertools import product
import numpy as np
from scipy import linalg as la
from numpy.polynomial.legendre import leggauss
from strip_assembly import stats, test, equal
rng=np.random.default_rng(34235332)

def nm(x):
    if x.size==0: return 0.
    return la.norm(x,2)

def sq(x):
    return float(np.vdot(x,x).real)

def V(n):
    x=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    return (x+x.conj().T)/nm(x+x.conj().T)

def geometry():
    # Each pair of clusters of sectors has its own frame.
    for k in (13,37,78):
        h=2*pi/(256*k)
        eps=h*2**-40
        g=2**28*eps
        s=.0312
        t=eps*.1
        for di in range(256):
            ang=2*pi*di/256
            chi=(ang+.5*pi)%pi-.5*pi
            sign=1 if cos(ang)>1.e-10 else -1
            # At a right angle use the sign implicit in the reduction.
            sign=1 if cos(ang-chi)>0 else -1
            axis=.5*chi
            if sign<0 and abs(chi)<=.1:
                axis+=.2
            centers=[]
            for o,r in [(0,1),(ang,sign)]:
                ends=o-axis+(np.arange(k+1)-k/2.+rng.uniform(-.125,.125,k+1))*h
                e=np.sqrt(1+s)*np.sin(ends)
                test('axial cosine',.68,np.min(r*np.cos(ends)))
                test('transverse range',max(abs(e)),.74)
                lo=np.minimum(e[1:],e[:-1])+g
                hi=np.maximum(e[1:],e[:-1])-g
                test('length lower',.4*h,min(hi-lo))
                test('length upper',max(hi-lo),2*h)
                centers.append(.5*(hi+lo))
                p=rng.uniform(lo,hi)
                d=np.sqrt(1+s-p**2)
                z=r*(d+rng.uniform(-4*t,4*t,len(p)))
                pr=p*np.sqrt(1+s)/np.sqrt(p*p+z*z)
                test('central inclusion',max(np.maximum(lo-g-pr,pr-hi-g)),0.)
                for m in (4*eps,2**31*eps,.0001):
                    pw=p+rng.uniform(-.1,.1,len(p))*h
                    dr=np.sqrt(1+s-pw**2)
                    zr=r*(dr+rng.uniform(-1,1,len(p))*m)
                    norm=np.sqrt(pw**2+zr**2)
                    ps=pw*np.sqrt(1+s)/norm
                    real=(ps>=lo-g)&(ps<=hi+g)
                    ideal=(pw>=lo)&(pw<=hi)
                    hit=(real!=ideal)
                    if hit.any():
                        test('edge support',max(np.minimum(abs(pw-lo+g),abs(pw-hi-g))[hit]),2**30*m)
                    a=np.vstack([pw,zr])/norm
                    b=np.vstack([pw,r*dr])/np.sqrt(1+s)
                    y=a/np.sqrt(r*zr+dr)-b/np.sqrt(2*dr)
                    test('smooth amplitude',np.max(la.norm(y,axis=0)),10*m)
                    test('shell in cylinder',np.max(abs(pw)),.76)
            if sign<0:
                match=abs(centers[0][:,None]+centers[1])<=16*h
                if np.any(match):
                    test('near orientation',abs(chi),.1)
                    delta=abs(centers[0][:,None]-centers[1])[match]
                    test('near transfer lower',.1+2*h,min(delta))
                    test('near transfer upper',max(delta)+2*h,.8)
    print('Projection, moving sectors, TE frames and edge geometry passed.')

def pair_integrals():
    for h in (.00001,.0004,.01):
        for q in (.001*h,.3*h,1.8*h,3*h,.04,.7):
            for lng1,lng2 in rng.uniform(.4,2,(15,2))*h:
                g=h*.001
                # Input block centered at zero and output at x.
                grid=np.linspace(q-3*h,q+3*h,201)
                start=np.maximum(-lng1/2,grid-lng2/2-q)
                stop=np.minimum(lng1/2,grid+lng2/2-q)
                width=np.maximum(0,stop-start)
                test('change of centers',np.sum(width)*6*h/200,5*h*h)
                x=(lng1+lng2)/2+2*g
                adj=max(0.,min(lng1/2,x+lng2/2-q)-max(-lng1/2,x-lng2/2-q))
                test('adjacent pair crossings',adj,q)
        # Multiplicity in the expected edge sum.
        m0=h*.4
        e=np.linspace(-.1,.1,301)[:,None]
        indices=np.arange(-250,251)
        for m in (h/500,h/10,3*h):
            # Projections with derivative .8 for the jitter.
            left=.8*(indices-.125)*h
            right=.8*(indices+.125)*h
            w=np.maximum(0,np.minimum(right,e+m)-np.maximum(left,e-m))/(.2*h)
            test('endpoint multiplicity',np.max(w.sum(axis=1)),20*m/h)
    print('Input length and center integrals passed.')

def mat(p,Z,sgn,s,B,eps,te):
    d=np.sqrt(1+s-p*p)
    g=1/np.sqrt(2*d)
    W=np.vstack([p,sgn*d])/np.sqrt(1+s) if te else np.ones((1,len(p)))
    return np.diag(Z-sgn*d)-sgn*eps*(1+s)*B*np.outer(g,g)*(W.T@W),W*g

def contour():
    for x,y,s in product(np.linspace(-.805,.805,23),np.linspace(-.01,.01,6),[0.,.03125]):
        p=x+1j*y
        d=np.sqrt(1+s-p**2)
        test('complex tilt slope',.25,((1+s)/d**3).real)
        for z in np.linspace(-.1,.1,6):
            d=np.sqrt(1+z-p**2)
            test('complex vertical slope',.3,(.5/d).real)
    for te,kind in product([True,False],[0,1,2,3]):
        m,n=3,4
        eps=2**-32
        B=V(m+n)
        sign=1 if kind==0 else -1
        # Test even at large transverse momenta.
        p=.734+np.linspace(0,.0001,m)
        if kind==0:
            q=.733-np.linspace(0,.00015,n)
        elif kind==1:
            q=-.710+np.linspace(0,.00015,n)
        elif kind==2:
            q=.65+np.linspace(0,.00015,n)
        else:
            q=-.734+np.linspace(0,.00015,n)
        L=.001 if kind!=3 else 1/32
        ss=1/64
        u=np.sqrt(1+ss-p*p)+np.linspace(-L/3,L/3,m)
        v=sign*np.sqrt(1+ss-q*q)+np.linspace(-L/3,L/3,n)
        def op(z):
            r=0. if kind==3 else z
            s=ss+z if kind==3 else ss
            H,l=mat(p+r,u,1,s,B[:m,:m],eps,te)
            K,rhs=mat(q+r,v,sign,s,B[m:,m:],eps,te)
            a=np.kron(H,np.eye(n))-np.kron(np.eye(m),K.T)
            X=(1+s)*B[:m,m:]*(l.T@rhs)
            return (-a if kind==3 else a),X.flatten(),H,K
        a0=np.repeat(p,n)-sign*np.tile(q,m)
        D=a0/8 if kind!=3 else np.ones(m*n)/4
        cap=np.sum(abs(B[:m,m:].flatten())**2/D)
        nd=leggauss(120)
        for v0 in np.linspace(.03,pi-.03,29):
            z=2*L*np.exp(1j*v0)
            A,X,_,_=op(z)
            cost=(A-A.conj().T)/2j-z.imag*np.diag(D)
            test('matrix slope',-min(la.eigvalsh(cost)),0.)
            test('moving signal',np.sum(abs(X)**2/D),4*cap)
        for M in (.1*L,L):
            def value(x):
                A,X,H,K=op(x)
                Z=la.solve(A+1j*M*np.eye(len(A)),X)
                a,U=la.eigh(H)
                b,Q=la.eigh(K)
                y=U.conj().T@X.reshape(m,n)@Q
                width=M*.4
                w=np.maximum(0,np.minimum(M-a[:,None],width-b)-np.maximum(-M-a[:,None],-width-b))
                test('pair spectral inequality',4*np.sum(abs(y)**2*w)/(M*width),40*M*sq(Z))
                return M*sq(Z)
            integral=L*sum(w*value(x*L) for x,w in zip(*nd))
            test('analytic pair integral',integral,64*cap)
    print('Two-sign contours, kernel averages and energy integration passed.')

def edge():
    # After changing the base axial coordinate, a narrow H-window
    # can be averaged inside an enlarged free weight.
    eps=.001
    for n in (7,29):
        D=rng.uniform(-4,4,n)*eps
        B=V(n)
        A=np.diag(D)+eps*B
        l,U=la.eigh(A)
        for a in (.005*eps,.7*eps,eps):
            length=np.maximum(0,np.minimum(.25*eps,a-l)-np.maximum(-.25*eps,-a-l))
            P=(U*length/(.5*eps))@U.conj().T
            test('averaged narrow projection',max(la.eigvalsh(P-np.diag(8*a/eps/(1+(D/(4*eps))**2)))),0.)
        dx=np.linspace(-50,50,20001)*eps
        m=eps*2.**np.arange(2,12)
        E=(abs(dx[:,None])>=.25*m)&(abs(dx[:,None])<=2*m)
        test('enlarged support count',np.max(E.sum(axis=1)),5)
        t=eps/25
        for a in (t,4*t,32*t,64*t):
            S=U[:,(abs(l)<a)&(abs(l)>=a*(0 if a==t else .5))]
            if S.shape[1]==0: continue
            Q=S@S.conj().T
            for m0 in m[:3]:
                hit=(abs(D)>=m0*.5)&(abs(D)<m0)
                T=np.diag(hit.astype(float))
                X=(U*(abs(l)+t)**(-.5))@U.conj().T
                lhs=m0*sq(T@X@Q)
                rhs=16/(a*m0)*(a*a*sq(T@Q)+eps**2*sq(T@B@Q))
                test('weighted edge control',lhs,rhs)
                test('high-mode comparison',nm(T@Q),min(1.,2*(a+eps)/m0))
    print('Free edge restrictions, axial averaging and high-energy weights passed.')

def graph():
    for _ in range(150):
        # Physical sector coordinates versus cylinder with a free complement.
        n=18
        k=21
        h=.03
        eps=.001
        t=.0001
        z=np.linspace(.8,1.5,n)
        U=np.zeros((k,n))
        U[:n,:]=np.diag(z)
        Zinv=np.zeros((k,n))
        Zinv[:n,:]=np.diag(1/z)
        d=rng.uniform(-.2,.2,k)
        d[:8]*=.01
        E=eps*V(k)
        L=np.diag(d)
        sharp=L+E
        sharp[:n,n:]=0
        sharp[n:,:n]=0
        C=U.T@sharp@U
        equal('reverse chart relation',sq(sharp@U-Zinv@C),0.)
        WT=np.sqrt(abs(d)+t)
        K=(sharp-L)/np.outer(WT,WT)
        l,Vk=la.eigh(K)
        er=(Vk*(l*(abs(l)>.125)))@Vk.conj().T
        eg=K-er
        v,X=la.eigh(C)
        T=WT[:,None]*(U@X)/np.sqrt(abs(v)+t)
        parts=[] ; cost=0.
        for i in range(14):
            a=2**i*t
            take=(abs(v)<a)&(abs(v)>=a*(0 if i==0 else .5))
            if not take.any():continue
            # Impose the kernel of each rank factor in this input window.
            # Keep the numerical rank with an absolute cutoff.
            A=T[:,take]
            _,s,Q=la.svd(er@A)
            B=A@Q.conj().T[:,np.count_nonzero(s>1.e-10):]
            test('per-window transfer',nm(B),20)
            parts.append(B)
            cost+=sq(eg@B)
            for j in range(14):
                b=2**j*t
                hit=(abs(d)<b)&(abs(d)>=b*(0 if j==0 else .5))
                base=(WT[hit,None]/d[hit,None])*(Zinv@X[:,take])[hit,:]*v[take]/np.sqrt(abs(v[take])+t)
                if j>i: test('base high output',nm(base),32*sqrt(a/b))
                if j<=i: test('base low output',nm(B[hit]),8*sqrt(b/a))
        out=np.hstack(parts)
        test('graph transfer',nm(out),2**10)
        test('HS error sum',cost,400*len(parts)*sq(eg))
        test('projected rank',sum(abs(l)>.125),64*sq(K))
        test('rank comparison',sum(abs(d)<t)-sum(abs(l)>.125),sum(abs(la.eigvalsh(sharp))<4*t))
    print('Chart change and spectral transfer passed.')

def margins():
    for b in (2000000,2**22,1.e8):
        a=log2(1+b)
        for u in np.linspace(b,2*b-1200-2*a,100):
            # h0=2^800 eps^2 ell^2/t, u=-log2(t), b=-log2(eps)
            c=2*b-800-2*a-u
            assert 399<c<b-799
            assert .5*u-b<-599-a
            assert -2*b+2*a+c+400<-u-300
            assert 3*u-4*b+4*a+1800>2*u-2*b+2*a-c+400
    for q in np.geomspace(.00001,10000,101):
        radii=q*(1+1/32)**(-.5*np.arange(-2048,2048))
        test('group multiplicity',np.sum((radii>=.1)&(radii<=.8)),512)
    print('Scale bounds and group multiplicity passed.')

def main():
    geometry()
    pair_integrals()
    contour()
    edge()
    graph()
    margins()
    for name,(n,v) in sorted(stats.items()):
        print('%-34s %5d tests, maximum ratio %.7g'%(name,n,v))
    print('PASS')
if __name__=='__main__':main()
