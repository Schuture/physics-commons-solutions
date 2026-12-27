"""Critical volume-variation tests for Section 8B."""
import numpy as np
rng=np.random.default_rng(832941)
def simultaneous():
    for R in [12,24,48,96,192]:
        m=0.;n=0.;p=0.;c=0.;k=256
        tau=.9/R
        for t in range(k):
            x,y=rng.random((2,R,R))
            # own label plus an unchanged independent auxiliary field
            H=x*(1.-x)*(2*y-1.)
            g=(1.-2*x)*(2*y-1.)
            f=x+tau*H
            assert np.amin(f)>0 and np.amax(f)<1
            z=np.sum(np.log1p(tau*g))
            w=np.exp(min(z,0.))
            assert abs(z-tau*np.sum(g))<2*.9**2
            m+=w
            n+=w*np.mean(y*(f**2-x**2))/tau
            p+=np.exp(z)
            c+=np.exp(-z)
        # integral of (2x)x(1-x)*y(2y-1)=1/36
        print(f'R={R}, E w={m/k:.7f}, E det={p/k:.7f}, E 1/det={c/k:.7f}, normalized variation {n/m:.8f}')
        assert m/k>.60 and abs(n/m-1./36)<.003
def green():
    # Finite periodic lattice, choose two strictly positive fields, define
    # their associated potentials, compare weighted Green and commutator terms.
    def A(x):
        return 4*x-sum(np.roll(x,i,axis=j) for i in [1,-1] for j in [0,1])
    for R in [14,22,48,96]:
        x=1.+rng.random((R,R))
        y=x+(rng.random((R,R))-.5)/R
        u=A(x)/x
        v=A(y)/y
        t=np.arange(R)*2*np.pi/R
        g=np.sin(t)[:,None]*np.sin(t)[None,:]
        # <y, (v-u) g x>=<y,A gx -g Ax>= <y-x,A gx-g Ax>
        one=np.sum(y*(v-u)*g*x)
        two=np.sum((y-x)*(A(g*x)-g*A(x)))
        bd=8*np.pi/R*np.linalg.norm(y-x)*np.linalg.norm(x)
        print('R, Green identity residual, current/bound',R,abs(one-two),abs(two)/bd)
        assert abs(one-two)<2.e-11 and abs(two)<=bd
if __name__=='__main__':
    simultaneous()
    green()
    print('critical variation tests passed')
