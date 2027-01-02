"""A high-order local Taylor solution for audit of the Gaussian-pulse proof.
All comparisons are numerical. No interval-enclosed assertions."""
import mpmath as mp
mp.mp.dps = 35

def column(a, detuning, phase, nsteps=144, order=42):
    # Expand g exp(+-i(lambda*t+phase)) directly; f'=(-t+i lambda)f.
    h = mp.mpf(18)/nsteps
    u,v = mp.mpc(1),mp.mpc(0)
    for j in range(nsteps):
        t = -9+j*h
        c = -t+mp.j*detuning
        f = [mp.exp(-t*t/2+mp.j*(detuning*t+phase))*a/2]
        g = [f[0].conjugate()]
        x,y = [u],[v]
        for n in range(order):
            x.append((-mp.j/(n+1))*mp.fdot(f,y[::-1]))
            y.append((-mp.j/(n+1))*mp.fdot(g,x[n::-1]))
            f.append((c*f[n]-(f[n-1] if n else 0))/(n+1))
            g.append(f[-1].conjugate())
        u,v = mp.polyval(x[::-1],h),mp.polyval(y[::-1],h)
    return u,v

def reflect(phases):
    # Action on a vector, no matrix powers.
    m = len(phases)*2
    def S(vec):
        return [2*mp.fsum(vec)/m-z for z in vec]
    def apply(w,p):
        return [u*v for u,v in zip(w,p)]
    P = [mp.exp(s*mp.j*phase) for phase in phases for s in (-1,1)]
    inv = [P[j^1] for j in range(m)]
    gamma = mp.acos(mp.re(mp.fsum(P))/m)
    v = [1]*m
    err = 0
    for step in range(1,42):
        v = S(apply(S(apply(v,P)),inv))
        prob = 1-abs(mp.fsum(v)/m)**2
        err = max(err,abs(prob-mp.sin(2*step*gamma)**2))
    print('reflections',m//2,mp.nstr(err,4))
    assert err<1e-26

if __name__=='__main__':
    phases = []
    for a in (1,2):
        for lam in (6,-12,20):
            u,v = column(a,lam,0)
            phase = mp.mpf('1.63')
            r,s = column(a,lam,phase,180,45)
            err = max(abs(r-u),abs(s-mp.exp(-mp.j*phase)*v))
            theta = -mp.arg(u)
            ratio = lam*theta/(a*a*mp.sqrt(mp.pi)/4)
            print(a,lam,*[mp.nstr(x,13) for x in (ratio,abs(v),err)],flush=True)
            assert err<1e-21 and abs(ratio-1)<.08
            assert abs(v)<mp.exp(mp.sqrt(mp.e)*a*mp.sqrt(mp.pi/2)-abs(lam))+mp.mpf('1e-17')
            phases.append(theta)
    reflect(phases[:1])
    reflect(phases)
