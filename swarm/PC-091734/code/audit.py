"""Independent diagnostics. No part of this script is a proof."""
from dataclasses import dataclass
from math import pi
import numpy as np
from scipy.linalg import expm, block_diag, norm

def absmax(x):
    return np.max(np.abs(x))

def make_tree(seed=42, n=8, d=4, extra=False):
    # Use the same RNG stream as the supplied data for seed=42, extra=False.
    rand = np.random.default_rng(seed)
    def unit():
        G = rand.standard_normal((d,d))+1j*rand.standard_normal((d,d))
        return np.linalg.qr(G)[0]
    H, J = [], []
    width = 1
    for t in range(n):
        fields, steps = [], []
        split = (t % (3 if extra else 2)==0)
        for h in range(width):
            Q = unit()
            Z = np.diag([1]*(d//2)+[-1]*(d//2))
            field = Q@Z@Q.conj().T
            if split:
                p = np.array([1,.3,1.e-12,.8]) if t==0 and d==4 else rand.uniform(size=d)
                if t==0:
                    p[0]=1
                op = np.concatenate([unit()*np.sqrt(p),unit()*np.sqrt(1.-p)],axis=0)
            else:
                op = unit()
            steps.append(op)
            fields.append(field)
        J.append(block_diag(*steps))
        H.append(block_diag(*fields))
        width *= 1+int(split)
    return H,J

@dataclass
class Interval:
    null: np.ndarray
    sig: np.ndarray
    first: np.ndarray
    remainder: list
    def delta(self):
        return self.sig-self.null

def run_tree(seed, n, d, extra):
    H,U = make_tree(seed,n,d,extra)
    clock = np.linspace(0,2,n+1)**(1 if not extra else 1.4)
    null = [np.eye(d,dtype=complex)[:,0]]
    for k in U:
        null.append(k@null[-1])
    assert absmax(null[1][d:])==0
    peaks = np.zeros(5)
    prob = 0
    for xi in (.25,1.3,8.2,37.7,200.,-10.34,0.):
        # expm of integrated generator, nonuniform cuts allowed.
        a = np.diff(clock)
        x = a*np.sinc(xi*a/(2*pi))*np.cos(.31+xi*(clock[1:]+clock[:-1])/2)
        V = [K@expm(-1j*c*F) for c,K,F in zip(x,U,H)]
        if xi>0:
            prob = max(prob,norm((V[0]@null[0])[d:])**2)
        back = [null[-1]]
        for op in reversed(V):
            back.append(op.conj().T@back[-1])
        back.reverse()
        # Compose first-order block matrices and the list of individually
        # transported cross terms. This uses a bottom-up computation.
        def recurse(i,j):
            if j==i+1:
                I = Interval(U[i],V[i],V[i]-U[i],[])
            else:
                k = (i+j)//2
                L,R = recurse(i,k),recurse(k,j)
                tem = [(R.sig@post, b, pre) for post,b,pre in L.remainder]
                tem += [(post, b, pre@L.null) for post,b,pre in R.remainder]
                tem += [(np.eye(R.sig.shape[0]),(i,k,j),np.eye(L.null.shape[1]))]
                I = Interval(R.null@L.null,R.sig@L.sig,R.first@L.null+R.null@L.first,tem)
            table[i,j] = I
            y = I.delta().conj().T @ back[j]
            Y[i,j] = y
            total = I.first.copy()
            projected = np.vdot(back[j],I.first@y)
            for post,(a,b,c),pre in I.remainder:
                A = table[a,b].first@pre
                total += post@table[b,c].delta()@A
                projected += np.vdot(Y[b,c],A@y)
            mass = lambda z: norm(z.reshape(-1,d),axis=1)
            residuals = [norm(total-I.delta()),np.max(mass(y)-2*mass(null[i])),
                         abs(np.vdot(y,y)-projected),0,np.max(mass(back[i])-mass(null[i]))]
            peaks[:] = np.maximum(peaks,residuals)
            return I
        Y,table = {},{}
        root = recurse(0,n)
        energy = sum(norm(table[i,i+1].delta()@null[i])**2 for i in range(n))
        for _,(a,b,c),_ in root.remainder:
            energy -= 2*np.vdot(Y[b,c],table[a,b].first@null[a]).real
        peaks[3] = max(peaks[3],abs(energy-norm(root.delta()@null[0])**2))
    print('seed',seed,'tree residuals [expansion,Y,pair,energy,X]',peaks,'signal-only mass',prob)
    assert max(peaks)<2e-12 and prob>1e-6

def parseval():
    # Real sign modulation, one-sided FFT, half weight at DC and Nyquist.
    n = 8192
    dur = 4
    y = 1.-2.*np.random.default_rng(713).integers(2,size=n)
    s = np.abs(np.fft.rfft(y)*dur/n)**2
    s[[0,-1]] *= .5
    check = (2*pi/dur)*.5*s.sum()
    print('Parseval', check, 'difference',check-pi*dur/2)
    assert abs(check-pi*dur/2) < 2e-13

def reset_test():
    # The prior is common along each path. Exercise the proof also on zero
    # probabilities and likelihoods exceeding the stopping threshold.
    r = np.random.default_rng(931)
    worst = np.zeros(4)
    for k in range(30):
        P,Q = np.ones(1),np.ones(1)
        live = np.array([True])
        hs = prior = loss = tv = stopmass = 0.
        for i in range(7):
            p,q = [r.dirichlet([.3,.5,.9],len(P)) for _ in range(2)]
            p[0,1] += p[0,2]
            p[0,2] = 0.
            h = np.sum((np.sqrt(p)-np.sqrt(q))**2,axis=1)
            prior += P@h
            hs += (live*np.sqrt(P*Q))@h
            P,Q = (P[:,None]*p).ravel(),(Q[:,None]*q).ravel()
            open_ = np.repeat(live,3)
            stop = open_ & (Q>4*P)
            live = open_ & ~stop
            loss += P[stop].sum()
            cut = open_ if i==6 else stop
            tv += .5*np.abs(P-Q)[cut].sum()
            stopmass += np.sum((np.sqrt(P)-np.sqrt(Q))[cut]**2)
        worst = np.maximum(worst, [abs(hs-stopmass),hs-2*prior,loss-hs,.5*np.abs(P-Q).sum()-tv-loss])
    print('S3 residuals [affinity,null weights,loss,TV]',worst)
    assert max(worst) < 2e-13

if __name__ == '__main__':
    run_tree(42,8,4,False)
    run_tree(873,11,6,True)
    parseval()
    reset_test()
