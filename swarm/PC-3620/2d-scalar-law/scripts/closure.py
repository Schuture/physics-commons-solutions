"""Small periodic example and local comparison tests (illustrative sizes)."""
from finite_torus import setup,geom
import numpy as np
from scipy.integrate import solve_ivp
pi=np.pi
rng=np.random.default_rng(1001)

def show(m,P,R):
    c,a=setup(m)
    h=1./(m-.5)
    # Compute Abel period matrix by uniform endpoint-free quadrature
    per=sum(geom(c,a,c+a*np.cos(theta))[0] for theta in 2*pi*np.arange(200)/200.)/200.
    assert np.linalg.det(per)>0
    vel=2*np.sqrt(c)
    winding=np.rint(np.linalg.solve(per,vel)*P/(2*pi))
    pert=2*pi*per@winding/P
    dw=np.linalg.norm(vel-pert,np.inf)
    assert dw<=pi*np.linalg.norm(per,np.inf)/P+1e-12
    phi0=rng.uniform(0,2*pi,m)
    def solve(init,vel,time):
        def step(t,phi):
            u=c+a*np.cos(phi)
            n=len(u)
            d=u[:,None]-c[None,:]
            np.fill_diagonal(d,1.)
            temp=d*d-a*a
            np.fill_diagonal(temp,1.)
            A=np.sqrt(c[:,None]/u[None,:])*(u-c)[None,:]/d.T
            np.fill_diagonal(A,np.sqrt(c/u))
            A=A*np.prod(abs(d)/np.sqrt(temp),axis=1)[None,:]
            return np.linalg.solve(A,vel)
        return solve_ivp(step,[0,time],init,method="DOP853",rtol=2e-12,atol=1.e-12,dense_output=True).sol
    def trace(angles):
        return -2*a*np.cos(angles).sum(axis=0)
    solution=solve(phi0,pert,P)
    er=np.linalg.norm(solution(P)-phi0-2*pi*winding,np.inf)
    print(f"m={m} P={P} R={R} n={winding.astype(int)} dVelocity={dw:.5g} closure residual={er:.3g}")
    assert er<1.e-5
    Aerr=Werr=0.
    for t in [0.,P*.377,P*.844]:
        s=np.linspace(0,R,250)
        exact=solve(solution(t),vel,R)(s)
        approx=solution(t+s)
        Aerr=max(Aerr,abs(approx-exact).max())
        Werr=max(Werr,abs(trace(approx)-trace(exact)).max())
    print("max angle and trace errors, bound:",Aerr,Werr,16*m**4*R*dw)
    assert Aerr<16*m**4*R*dw and Werr<16*m**4*R*dw
    # Piecewise-constant midpoint approximation. Test interiors and exterior
    # independently at two subdivisions. Discriminants can grow rapidly.
    testpoints=np.r_[np.linspace(-.11*h,-.01*h,10),
                (c[:,None]+np.linspace(-.29*h,.29*h,61)).ravel()]
    for jump in [.04,.02]:
        n=int(np.ceil(P/jump))
        dt=P/n
        V=trace(solution((np.arange(n)+.5)*dt))
        M1=M4=np.ones(len(testpoints))
        M2=M3=np.zeros(len(testpoints))
        for v in V:
            k=np.sqrt((testpoints-v).astype(complex))
            C=np.cos(k*dt).real
            S=(np.sin(k*dt)/k).real
            T=(v-testpoints)*S
            M1,M2,M3,M4=C*M1+S*M3,C*M2+S*M4,T*M1+C*M3,T*M2+C*M4
        tr=abs(M1+M4)
        print(f"  midpoint steps {n}, sup|W|={abs(V).max():.5g}, min log|tr|={np.log(tr).min():.5g}, samples in bands={(tr<=2).sum()}/{len(tr)}")
        assert min(tr)>2.
if __name__=="__main__":
    show(2,400,10)
    show(3,640,16)
    show(4,960,20)
