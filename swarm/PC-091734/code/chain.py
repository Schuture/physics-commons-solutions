"""Numerical independent checks for the paired-reference search.
Use the exact one-period propagator in the detuning frame for long trials.
The second solver integrates the controls in the original frame for short trials.
"""
import numpy as np
from numpy.linalg import norm, matrix_power
from scipy.linalg import expm
from scipy.integrate import solve_ivp

RHO=1.e-3

def prop(H,T,nsteps,x0):
    sh=x0.shape
    def rhs(t,x):
        return (-1j*H(t)@x.reshape(sh)).ravel()
    if T<=1.e-15:
        return x0
    sol=solve_ivp(rhs,(0.,T),x0.ravel(),method='DOP853',
                  rtol=1.e-12,atol=5.e-15,max_step=T/nsteps)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol.y[:,-1].reshape(sh)

def run(M,N,offset,a,phase,short=False):
    nu=M+np.arange(N)+.5
    xi=M+offset
    n=3*N+1
    basis=np.eye(n,dtype=complex)
    s=basis[:,0]
    plus,minus,targets=np.split(basis[:,1:],3,axis=1)
    A=(plus+minus)/np.sqrt(2.)
    B=(plus-minus)/np.sqrt(2.)
    C=RHO*np.outer(A.sum(axis=1),s)/np.sqrt(N)+B@targets.T
    g=a/2
    signs=np.repeat([0.,1.,-1.,0.],[1,N,N,N])
    K=np.r_[0.,nu,-nu,np.zeros(N)]
    delta=nu-xi
    T=np.sqrt(N)/(4*RHO) if not short else .87
    H=np.diag(K-signs*xi)+g*(C+C.T)
    def slow_fast(t):
        P=g*np.exp(2j*signs*(xi*t+phase))[:,None]*C
        return H+P+P.conj().T
    def lab(t):
        P=np.exp(1j*K*t)[:,None]*C
        return a*np.cos(xi*t+phase)*(P+P.conj().T)
    r=np.hypot(g,delta)
    eta=g*RHO/np.sqrt(N)
    h= -eta*B@(delta/r**2)
    Omega=eta*norm(g/r)
    d= (g*A-targets*delta)@(eta*g/(r**2*Omega))
    resid=max(norm(H@(s+h)-Omega*d), norm(H@d-Omega*s), abs(norm(d)-1))
    z=np.cos(Omega*T)*(s+h)-1j*np.sin(Omega*T)*d
    slow=expm(-1j*H*T)@s
    assert resid<2.e-12 and norm(h)<=RHO
    assert norm(z-slow)<=RHO*(1+Omega*T)+1.e-10
    if not short:
        assert 1/(8*np.sqrt(2))-1e-10<=Omega*T<=1
        assert abs(d@slow)>.05
    period=np.pi/xi
    cycles=int(T/period)
    exact=prop(slow_fast,period,18,basis)
    state=matrix_power(exact,cycles)@s
    state=prop(slow_fast,T-cycles*period,18,state)
    if short:
        independent=prop(lab,T,140,s)
        undo=np.exp(1j*((K-signs*xi)*T-signs*phase))
        assert norm(undo*state-independent)<1.e-9
    assert abs(norm(state)-1)<1.e-7
    # 1-s survival is evaluated as a sum of squares.
    return np.array([resid,abs(Omega*T),norm(slow-z),norm(state-slow),
                     norm(slow[1:])**2,norm(state[1:])**2,abs(norm(state)-1)])

if __name__=='__main__':
    for phase in (0.,1.455,3.14):
        run(19.,4,2.125,1.43,phase,True)
    print('short trials verified against original control frame')
    print('M N max_resid min_OmegaT max_zerr max_fast min_slow_p min_full_p max_normerr')
    rng=np.random.default_rng(112358)
    for M,N in [(2003.,1),(2053.,3),(4001.,8),(9007.,21),(12007.,37)]:
        samples=[(x,a,b) for x in (0.,.5,N/2,N) for a in (1.,2.) for b in (.0,1.17)]
        samples += [(N*rng.random(),1+rng.random(),2*np.pi*rng.random()) for _ in range(5)]
        table=np.array([run(M,N,*p) for p in samples])
        maximum=table.max(axis=0)
        maximum[[1,4,5]]=table.min(axis=0)[[1,4,5]]
        print(int(M), N,*(f'{x:.5g}' for x in maximum),flush=True)
