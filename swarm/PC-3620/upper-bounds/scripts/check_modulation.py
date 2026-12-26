#!/usr/bin/env python3
"""Finite-frequency tests of the transfer argument and Fourier estimates."""
from check_divisor import *

def periodic(n,P):
    c=Curve(edges(n))
    v=np.pi*np.rint(P*c.k/np.pi)/P-c.k
    g=solve_ivp(lambda t,a:Curve(a).field()@v,[0.,1.],c.a,rtol=1.e-12,atol=2.e-13)
    assert g.success
    c=Curve(g.y[:,-1])
    close("grid alignment",np.pi*np.rint(P*c.k/np.pi)/P,c.k)
    phase=rng.uniform(0.,2*np.pi,n)
    u=solve_ivp(c.phase_rhs,[0.,P],phase,method="DOP853",rtol=3.e-11,atol=1.e-12,dense_output=True)
    assert u.success
    close("period of divisor",u.sol(P),phase+2*c.k*P,1.e-6)
    return c,u
def theta_matrix(c,x):
    m=c.c+c.d*np.cos(x)
    a=np.sqrt((m-c.b)*np.where(c.I,1.,(m[:,:,None]-c.l)*(m[:,:,None]-c.u)).prod(axis=2))
    Q=chebvander(m-1.,c.N-1)*c.sign[None,:,None]/a[:,:,None]
    return (np.linalg.solve(Q,(2*c.d*np.sin(x))[:,:,None])[:,:,0])@c.T

def tr_test(c,u,P):
    h=2/c.N
    Z=lambda x:c.b-2*c.d@np.cos(u.sol(x))
    for _ in range(6):
        k=rng.uniform(.39,1.6)
        r=rng.uniform(1.1,5.)/k
        eta=.5*k/r
        E=c.b+k*k
        z=E+1j*eta
        X=rng.uniform(0.,P-r)
        Xs=np.linspace(X,X+r,45)
        A=lambda zz,x:np.array([[0.,k],[(Z(x)-zz)/k,0.]])
        T=lambda zz:solve_ivp(lambda x,y:(A(zz,x)@y.reshape(2,2)).ravel(),[X,X+r],
                    np.eye(2,dtype=complex).ravel(),t_eval=Xs,method='DOP853',rtol=1.e-11,atol=1.e-12).y.T.reshape(-1,2,2)
        F=lambda zz:np.stack([la.expm(np.array([[0.,k],[(c.b-zz)/k,0.]])*(t-X)) for t in Xs])
        Tz=T(z);Fz=F(z);Te=T(E);Fe=F(E)
        eps=np.sqrt(h*r/k)
        amp=lambda M:np.linalg.norm(M,ord=2,axis=(-1,-2)).max()
        # Numerical constants are just test thresholds for small curves.
        test("real transfer estimate",amp(Te-Fe),30*np.log(2*c.N)**5*eps)
        test("complex transfer estimate",amp(Tz-Fz),50*np.log(2*c.N)**5*eps)
        test("uniform free matrix",amp(Fz),np.exp(.5))
        test("change of energy",amp(Te-Fe),amp(Tz-Fz)*(1+eta*r/k*amp(Fz))*np.exp(eta*r/k*amp(Tz))+1.e-8)
        def sol(a,sign):
            r=gv(c,u.sol(a),z)
            return r[1]+sign*r[2]
        for sign in [1.,-1.]:
            R=solve_ivp(lambda x,y:np.array([sol(x,sign)]),[X,X+r],np.zeros(1,complex),method='DOP853',
                      rtol=1.e-11,atol=1.e-12).y[0,-1]
            close("complex fundamental solution",Tz[-1]@np.r_[1.,sol(X,sign)/k],
                  np.exp(R)*np.r_[1.,sol(X+r,sign)/k],8.e-6)
            test("reduced phase on interval",abs(R-sign*1j*np.sqrt(z-c.b)*r),100*np.log(2*c.N)**5*eps)
        G=point(c,u.sol(X),E);G2=point(c,u.sol(X+r),E)
        C=np.diag([np.sqrt(k),1./np.sqrt(k)])
        close("quadratic evolution at real energy",Te[-1]@C@G@C@Te[-1].T,C@G2@C,2.e-6)
def fourier(c,u,P):
    M=P*10
    x=np.arange(M)*P/M
    ph=u.sol(x).T
    h=2./c.N
    t=theta_matrix(c,ph)/h
    close("single phase derivative representation",t[13],tangents(c,ph[13])/h)
    f=np.fft.fft(t,axis=0)/M;w=np.fft.fftfreq(M,d=P/M)*2*np.pi
    K=2*np.sqrt(c.c-c.b)
    A=abs(abs(w[:,None])-K)
    test("frame norm for full derivative",la.svdvals(f)[0],5*np.log(2*c.N)**4)
    for a in [1.,.5,.25,.125]:
        I=(K>=a)&(K<2*a)
        if not np.any(I):continue
        Q=h/a
        while Q<a:
            test("L2 tail of tangent column",np.linalg.norm(f[:,I]*(A[:,I]>=Q),axis=0),20*np.sqrt(h/(a*Q)))
            J=(A[:,I]>=Q)&(A[:,I]<2*Q)
            test("dyadic overlaps",J.sum(axis=1),10*(1+a*Q/h))
            U=f[:,I]*J
            test("dyadic Bessel bound",la.svdvals(U)[0],np.sqrt(J.sum(axis=1).max())*np.linalg.norm(U,axis=0).max()+1.e-9)
            Q*=2
    print("N=%2d L=%4d derivative/h   max column %.6g, L2 norm %.6g"%
        (c.N,P,np.linalg.norm(f,axis=0).max(),la.svdvals(f)[0]))

def multiplier():
    t=np.arange(.5,12000.)/12000
    for _ in range(800):
        a,b=np.exp(rng.uniform(0.,8.,2))
        A=np.abs(np.exp(1j*a*t)-1.)
        B=np.abs(np.exp(1j*b*t)-1.)
        test("small arcs",np.mean(A<.02),.2)
        test("Fourier lower bound",.02**4/2.,np.mean((A*B)**2))
        v=(a+b)/2;f=(a-b)/2
        close("annihilator multiplier",np.abs(np.exp(2j*v*t)-2*np.exp(1j*v*t)*np.cos(f*t)+1.),A*B)
if __name__=="__main__":
    multiplier()
    for n in [2,3,5,9]:
        P=45*n
        c,u=periodic(n,P)
        tr_test(c,u,P)
        fourier(c,u,P)
    for k,(n,m) in sorted(stats.items()):
        print(f"{k:44s} n={n:7d} max ratio {m:.9g}")
    print("PASS")
