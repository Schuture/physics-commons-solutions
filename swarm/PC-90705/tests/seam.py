"""Twist and dimer boundary checks for Appendix U. Numerical, including enumerations."""
from math import pi
import numpy as np
from scipy.optimize import root
from scipy.integrate import quad
from spin import bits,T,F
from twist import twist,d_twist
from bethe import roots as standard_roots, mono

def shifted_roots(N,alpha,z=0.):
    n=N//2
    levels=np.arange(n)-(n-1.)/2+alpha
    def eq(u):
        x=u[:,None]-u[None,:]
        if z:
            p=np.arctan(np.tanh(z*u)/np.tan(z/2))
            r=np.arctan(np.tanh(z*x)/np.tan(z))
        else:
            p=np.arctan(2*u)
            r=np.arctan(x)
        return (N*p-r.sum(axis=1))/pi-levels
    def jac(u):
        r=1./(1+(u[:,None]-u[None,:])**2)
        return (np.diag(2*N/(1+4*u*u)-r.sum(axis=1))+r)/pi
    x=np.arcsinh(np.tan(2*pi*levels/N))/pi
    if z:
        x=np.arctanh(np.tan(z/2)*np.tan(pi*levels/N))/z
    sol=root(eq,x,jac=None if z else jac,tol=3.e-13)
    u=sol.x
    assert np.max(abs(eq(u)))<1.e-9 and np.all(np.diff(u)>0)
    return u

def small(N,alpha,z):
    u=shifted_roots(N,alpha,z)
    n=N//2
    phase=np.exp(1j*pi*alpha)
    sel=bits(N).sum(axis=1)==n
    D=np.prod(bits(N).reshape(-1,n,2).sum(axis=-1)==1,axis=-1)[sel]
    a=np.zeros(N)
    a[0]=alpha*2*pi
    def row(x):
        if z:
            m=mono(N,z*(1-x)/2,z)/np.sin(z/2)**N
            m=m[0,0]/phase+m[1,1]*phase
        else:
            m=2**N*twist(N,(1-x)/2,a)
        return m[np.ix_(sel,sel)]
    def eigen(x):
        if z:
            Q=lambda x:np.prod(np.sin(z*(x/2-1j*u)))
            f=lambda x:np.sin(z*(1+x)/2)/np.sin(z/2)
        else:
            Q=lambda x:np.prod(x-2j*u)
            f=lambda x:1+x
        return (-1)**n*(f(x)**N*Q(x-2)/phase+f(-x)**N*Q(x+2)*phase)/Q(x)
    vals,m=np.linalg.eigh(row(0.))
    v=m[:,-1]
    assert abs(D@v)>1.e-6
    err=0.
    for x in [0.,.18,-.49,.43j,.1+.58j,1.]:
        lam=eigen(x)
        err=max(err,np.linalg.norm(row(x)@v-v*lam)/abs(lam))
    if z==0.:
        e=-.5*d_twist(N,a)[np.ix_(sel,sel)]-N/4*np.eye(len(v))
        err=max(err,abs(np.vdot(v,e@v)-(N/4-np.sum(2/(1+4*u*u)))))
        for w in [-.09+.63j,.14+.28j,.0+1.05j]:
            inv=abs(eigen(1-2*w)*eigen(-1-2*w)/(4*(1-w**2))**N-1)
            assert inv<=3*abs(np.tan(pi*w/2))**N+1.e-11
        lam=np.linalg.eigvalsh(T(N))
        gap=N*np.log(lam[-1]/np.max(abs(lam[:-1])))
        tilted=N*np.log(lam[-1]*2**N/vals[-1])
        assert 0<tilted<=gap+1.e-11
        print("N=%d  alpha=%.3f  N*gap=%.8f  N*seam=%.8f"%(N,alpha,gap,tilted))
    return err

def size(N,alpha):
    u=shifted_roots(N,alpha)
    s=standard_roots(N,0)
    # Combine the two phases in the TQ formula at x=0
    row=np.log(2*abs(np.cos(pi*alpha+np.arctan(1/u).sum())))+.5*np.log1p(1/u**2).sum()
    ref=np.log(2)+.5*np.log1p(1/s**2).sum()
    E=lambda u:N/4-np.sum(2/(1+4*u*u))
    th=N*(E(u)-E(s))/(pi/2)
    assert abs((row-N*F)*N)<1.0
    # e and the two half-line values in the counting argument
    def e(x):
        return (N*np.arctan(2*x)-np.arctan(x-u).sum())/pi-alpha-np.sum(u<x)+len(u)/2
    def rho(x):
        return np.exp(-pi*x)/(1+np.exp(-2*pi*x))
    r=[]
    for sg in [1,-1]:
        y=u*sg
        y.sort()
        def scaled(x): return sg*N*e(sg*x)*rho(x)
        b0=sg*e(0)
        t=quad(scaled,0,16,points=y[y>0],limit=N+200,epsabs=1.e-10)[0]
        r.append(alpha**2/4-.5*b0**2-t)
    assert abs(r[0]-r[1])<1.e-9
    print("%4d    %11.7f   %11.7f     %.9f    %.9f"%(N,N*(ref-row),th,*r))

def annulus(N,h):
    # ice rows r=0..h-1. Layer j has black faces between adjacent
    # sites (i,i+1) exactly when i+j is even, i=0..N-1.
    assert N%2==h%2==0
    theta=.87*pi
    x=.17
    cos=np.cos(theta/2)
    pairs=[(i,i+1) for i in range(0,N,2)]
    def step(b,j):
        return (b%N,j)
    def bsite(b,j):
        return step(b-((b+j)%2),j)
    vertices=[step(i,j) for j in range(h+1) for i in range(0,N) if (i+j)%2==0]
    V=len(vertices)
    def loops(mask):
        connections={pt:pt for pt in vertices}
        def find(v):
            while v!=connections[v]:
                v=connections[v]
            return v
        turn=[]
        # column contains both top and bottom half-sites, joined by a horizontal edge
        for r in range(h):
            for i in range(N):
                o=mask>>(r*N+i)&1
                a,b=bsite(i,r),bsite(i,r+1)
                if o:
                    connections[find(a)]=find(b)
                # bit 0 for lower-to-left + upper-to-right turns; weight a=1+x
                turn.append((i+r)%2 if o else 1-(i+r)%2)
        k=len(set(map(find,vertices)))
        top=any(find((a,0))==find((b,h)) for a in range(0,N,2) for b in range(0,N,2))
        # Vertices of loop graph are vertical edges at each layer plus the
        # horizontal edges, each vertical endpoint joined according to turn.
        graph={}
        def join(i,j,w=0):
            graph.setdefault(i,[]).append((j,w))
            graph.setdefault(j,[]).append((i,-w))
        cap=set()
        for a,b in pairs:
            for r in (0,h):
                join(r*N+a,r*N+b)
                cap.add(r*N+a)
        for r in range(h):
            for i in range(N):
                u=N*(h+1+r)
                j=r*N+i
                lower=j+N*turn[j]
                upper=j+N*(1-turn[j])
                join(lower,u+i)
                join(upper,u+(i+1)%N,int(i==N-1))
        count=wind=0
        for a in list(graph):
            if a in graph:
                count+=1
                v=a; w=0; touch=False
                while v in graph:
                    touch=touch or v in cap
                    choices=graph.pop(v)
                    i,b=next(((i,b) for i,b in choices if i in graph),choices[0] if choices[0][0]==a else choices[-1])
                    w+=b
                    v=i
                assert v==a and abs(w)<=1
                assert not (top and w and not touch)
                wind+=abs(w)
        assert count==2*k+mask.bit_count()-V
        return count,wind,top,sum(turn)
    sums=np.zeros(4)
    for b in range(1<<(N*h)):
        l,w,t,m=loops(b)
        v=(1-x)**m*(1+x)**(N*h-m)
        sums+=2.**l*np.array([1.,cos**w,t,v*cos**w])
    a=np.zeros(N); a[0]=theta
    D=np.prod(bits(N).reshape(-1,N//2,2).sum(axis=-1)==1,axis=-1)
    for i,r,t in [(0,0.,0.),(1,0.,1.),(3,x,1.)]:
        A=2**N*twist(N,(1-r)/2,a*t)
        val=D@np.linalg.matrix_power(A,h)@D
        assert abs(val/sums[i]-1)<1.e-10,(val,sums,i)
    assert sums[2]*cos**N<=sums[1]
    print("%dx%d caps, Z=%.0f crossing=%.7f seam ratio=%.7f"%(N,h,sums[0],sums[2]/sums[0],sums[1]/sums[0]))

if __name__=="__main__":
    err=max(small(N,a,z) for N in (4,6,8) for a in (.2,.45,.49) for z in (0.,.74,pi/2))
    assert err<1.e-9
    print("Rational, trigonometric, free seam eigenvalue errors <= %.3g"%err)
    print("N   scaled log ratio   scaled energy   J on right   J on left")
    print("Expected limiting scaled difference",pi*.45**2)
    for N in (8,16,32,64,128,256,512,1024): size(N,.45)
    annulus(4,2); annulus(6,2); annulus(4,4)
    print("PASS")

