"""Checks for the analytic-amplitude and full-reset estimates.
The radius and frequency sets here are sampled, and no continuous bound is
inferred from this test.
"""
import numpy as np
from numpy.linalg import norm
from functools import lru_cache

def experiment(freq, scale):
    rng = np.random.default_rng(81506)
    n = 32
    I = np.eye(2, dtype=complex)
    a, b, c = (rng.normal(size=(3, n)))
    axes = np.array([[[x, y-1j*z], [y+1j*z, -x]] for x, y, z in zip(a, b, c)])
    axes /= np.sqrt(a*a+b*b+c*c)[:, None, None]
    t = .079+np.arange(n)*scale
    angles = scale*np.sinc(freq*scale/(2*np.pi))*np.cos(freq*(t+.5*scale)+.51)
    def response(amplitude):
        u = amplitude*angles[:, None, None]
        return np.cos(u)*I - 1j*np.sin(u)*axes

    def nodes(i,j):
        if j>i+1:
            yield from nodes(i,(i+j)//2)
            yield from nodes((i+j)//2,j)
        yield i,j
    tree = list(nodes(0,n))
    def root(i,j):
        return next((a,b) for a,b in tree if a<=i and b>=j)
    # All consecutive subsegments. Each smallest container has a single charge.
    samples = 8*np.exp(2j*np.pi*np.arange(24)/24)
    costs = dict.fromkeys(tree,0.)
    data = []
    for amp in samples:
        V = response(amp)
        sums = np.concatenate([np.zeros((1,2,2)), np.cumsum(V-I,axis=0)])
        for i,j in tree:
            p = sums[i:j+1]
            costs[i,j] = max(costs[i,j], norm(p[:,None]-p[None,:],ord=2,axis=(-2,-1)).max()**2)
        data.append((V,sums))
    @lru_cache(None)
    def budget(i,j):
        return sum(costs[u,v] for u,v in tree if (v-u==1 and i<=u<j) or (v-u>1 and i<(u+v)//2<j))
    residual, ratio, checks = 0., 0., 0
    for V,sums in data:
        @lru_cache(None)
        def full(i,j):
            return V[j-1]@full(i,j-1) if j>i else I
        @lru_cache(None)
        def parts(i,j):
            addition = sums[j]-sums[i]
            return full(i,j), addition, full(i,j)-I-addition
        for i in range(n):
            for j in range(i+2,n+1):
                q = sum(root(i,j))//2
                F,A,E = parts(i,j)
                U,B,L = parts(i,q)
                W,C,R = parts(q,j)
                residual=max(residual,norm(E-(W@L+R@U+C@B-R@L)))
                if budget(i,j) <= .01:
                    checks += 1
                    ratio=max(ratio, norm(E,ord=2)/budget(i,j))
                    assert norm(F,ord=2)<=2
    assert residual < 1e-12 and ratio < 8 and checks
    print('frequency',freq,'tested',checks,'identity',f'{residual:.3g}','cost ratio',f'{ratio:.6g}')

def chain():
    # Bernoulli instruments on a fresh spin at each node, one fixed unknown
    # frequency and phase per tree. The duration depends on the entire prefix.
    def divergence(freq,phase,a):
        total=0.
        def visit(i,t,p,q):
            nonlocal total
            if i>=32:
                return p*np.log(p/q)
            dt=.27+.13*np.sin(1.59*i)
            beta=.3+.18*np.cos(i)
            th=a*(np.sin(freq*(t+dt)+phase)-np.sin(freq*t+phase))/freq
            u=np.cos(beta)**2
            v=np.cos(beta+th)**2
            total+=p*(u*np.log(u/v)+(1-u)*np.log((1-u)/(1-v)))
            return visit(2*i,t+dt,p*u,q*v)+visit(2*i+1,t+dt,p*(1-u),q*(1-v))
        result=visit(1,0.,1.,1.)
        return abs(result-total)
    worst=max(divergence(x,t,b) for x in [3.,7.,11.,31.] for t in [0.,.47,2.,3.] for b in [1.,1.43,2.])
    assert worst < 1e-13
    print('KL chain rule',f'{worst:.3g}')

if __name__ == '__main__':
    for f,s in [(5.,.0007),(71.,.003),(193.,.005)]:
        experiment(f,s)
    chain()
