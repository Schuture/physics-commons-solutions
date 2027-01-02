"""Random, sparse and adversarial circuits. Each row uses every mask, with
no photon cutoff. Sampled minima have no optimality interpretation."""
from optics import *
from decimal import Decimal as D, localcontext
import multiprocessing as mp
from itertools import product
import csv, argparse

def blocks(k,n):
    # B/lambda for independent downconversion pairs, first pair split into
    # two groups of sizes left,right with equal amplitudes on each leg.
    assert k%2==0 and 2<=k<=n
    left = (n-k+2)//2
    right = n-k+2-left
    v = np.ones((left,right))/np.sqrt(left*right)
    a = np.block([[np.zeros((left,left)),v],[v.T,np.zeros((right,right))]])
    return linalg.block_diag(a,*[np.array([[0.,1.],[1.,0.]])]*(k//2-1))

def cross(n):
    # Full filling. A four-mode bipartite block and singleton-leg pairs.
    assert n>=4 and n%2==0
    a = np.zeros((4,4))
    a[:2,2:] = a[2:,:2] = np.array([[1.,1.],[1.,-1.]])/np.sqrt(2)
    return linalg.block_diag(a,*[np.array([[0.,1.],[1.,0.]])]*(n//2-2))

def make(case):
    kind,m,k,v,seed,obs = case
    r = np.random.default_rng(seed)
    if kind=='Haar':
        b = pair(frame(m,k,r),v)
    elif kind=='unequal':
        vv = np.linspace(v/10,v,k)
        b = pair(frame(m,k,r),vv)
        return b, np.prod((1+vv)**(-.5))
    elif kind=='identity':
        b = pair(np.eye(m)[:,:k],v)
    elif kind=='Fourier':
        a = np.arange(m)
        b = pair((np.exp(2j*np.pi*a[:,None]*a[None,:k]/m)/np.sqrt(m)),v)
        t = (a[:,None]+a[None,:])%m
        b[(t!=0)&((k*t)%m==0)] = 0.0
    elif kind=='split':
        b = pair(np.ones((m,1))/np.sqrt(m),v)
    elif kind in ['twin','twin-rotated','cross','isolated-pair']:
        if kind=='cross':
            a = cross(m)
        elif kind=='isolated-pair':
            a = np.zeros((m,m))
            a[0,1] = a[1,0] = 1.
        else:
            a = blocks(k,m)
        if kind=='twin-rotated':
            g = r.normal(size=(m,m))+1j*r.normal(size=(m,m))
            u = linalg.expm(.001*(g-g.conj().T)/np.sqrt(m))
            a = u@a@u.T
        b = np.sqrt(v/(1+v))*a.astype(complex)
    else:
        raise ValueError(kind)
    return np.ascontiguousarray((b+b.T)/2), (1+v)**(-k/2)

def decimals(b,keep,digits=85):
    # High-precision Schur recursion. Independent complex determinants
    # are used in optics.mass_mp. The integer comparison is separate.
    m = len(b)
    def schur(g):
        if not g: return [D(1)]
        n = len(g)-2
        a,t,c = g[n][n],g[n][n+1],g[n+1][n+1]
        det = a*c-t*t
        assert det>0
        s = det.sqrt()
        h = []
        for i in range(n):
            x = (c*g[i][n]-t*g[i][n+1])/det
            y = (a*g[i][n+1]-t*g[i][n])/det
            h.append([g[i][j]-x*g[n][j]-y*g[n+1][j] for j in range(n)])
        return schur([row[:n] for row in g[:n]])+[v/s for v in schur(h)]
    with localcontext() as ctx:
        ctx.prec = digits
        g = [[D(int(i==j))-D(float(b[i//2,j//2].real if i%2==j%2==0 else
                     -b[i//2,j//2].real if i%2==j%2==1 else b[i//2,j//2].imag))
              for j in range(2*m)] for i in range(2*m)]
        p = schur(g)
        den = p[-1]
        for bit in range(m):
            for s in range(len(p)):
                if s>>bit & 1: p[s] -= p[s^(1<<bit)]
        assert all((v/den>D(10)**(-digits+10) if flag else
                    abs(v/den)<D(10)**(-digits+8)) for v,flag in zip(p,keep))
        return np.array([float(v/den) if flag else 0. for v,flag in zip(p,keep)])

def direct_check(p,gap):
    # Rebuild both draws from scratch, allocating fallback only off support.
    n = len(p)
    m = n.bit_length()-1
    h = np.zeros((n,n))
    for i in range(n):
        for j in range(n):
            h[i,j] = (m if i==j else int((i^j).bit_count()==1))/(2*m)
    joint = p[:,None]*h
    q = joint.sum(0)
    rev = np.zeros_like(h)
    rev[q>0] = joint.T[q>0]/q[q>0,None]
    rev[q==0,-1] = 1
    kern = h@rev
    flow = p[:,None]*kern
    assert np.max(np.abs(flow-flow.T))<1e-12
    assert np.max(np.abs(kern.sum(1)-1))<1e-12
    ok = p>0
    assert np.all(kern[np.ix_(ok,~ok)]==0)
    sym = np.sqrt(p[ok,None]/p[None,ok])*kern[np.ix_(ok,ok)]
    e = np.linalg.eigvalsh(sym)
    assert e[0]>=-1e-12 and abs(e[-1]-1)<1e-12
    assert abs(gap-(1-e[-2] if len(e)>1 else 1))<1e-10
    f = np.random.default_rng(275).normal(size=n)
    v = np.sum(joint*(f[:,None]-(rev@f)[None,:])**2)
    assert abs(v-p@(f*(f-kern@f)))<1.e-11

def run(case):
    kind,m,k,v,seed,obs = case
    b,p0 = make(case)
    keep = positive(b)
    p = mass(b,keep)
    how = 'longdouble'
    if p[keep].min()<2e-12 or kind in ('twin-rotated','Fourier'):
        y = decimals(b,keep)
        assert np.max(abs(y-p))<1e-11
        p = y
        how = 'decimal'
    assert abs(p[0]-p0)<2e-12
    if kind=='identity':
        x = np.zeros(m); x[:k] = v
        dark = 1/np.sqrt(1+x)
        expected = np.prod(np.where(masks(m),1-dark,dark),axis=1)
        assert np.max(abs(p-expected))<1e-12
    p = p.reshape((-1,1<<obs)).sum(0)
    gap,err = spectrum(p)
    if obs<=8: direct_check(p,gap)
    if kind=='isolated-pair' and obs==m: assert abs(gap-1/m)<1.e-12
    orig,strong = bounds(obs,v)
    assert err<=1e-10 and gap>=strong>orig
    return dict(kind=kind,d=m,k=k,nu=v,seed=seed,measured=obs,
                support=int((p>0).sum()),unreachable=int(((proposal(obs)@p)==0).sum()),
                min_p=float(p[p>0].min()),precision=how,gap=gap,residual=err,
                draft=orig,improved=strong,ratio=gap/strong)

def jobs():
    rng = np.random.default_rng(6460)
    def add(kind,m,k,v,obs=None):
        return (kind,m,k,v,int(rng.integers(2**31)),obs or m)
    for m in range(1,13):
        yield add('identity',m,0,0)
        for v in (.25,2.,25.):
            for k in sorted(set([1,max(1,m//2),m])):
                for _ in range(6): yield add('Haar',m,k,v)
                yield add('identity',m,k,v)
                yield add('Fourier',m,k,v)
            yield add('split',m,1,v)
            yield add('unequal',m,m,v)
            if m>1:
                yield add('isolated-pair',m,2,v)
                yield add('Haar',m,m,v,(m+1)//2)
                yield add('unequal',m,m,v,m-1)
                yield add('twin',m,2,v)
                yield add('twin-rotated',m,2,v)
            if m>=4 and m%2==0:
                yield add('cross',m,m,v)
                yield add('twin',m,4,v)
                yield add('twin-rotated',m,4,v)
    for m in [6,8,12]:
        for v in [1.e-4,1000.]:
            for kind,k in [('split',1),('twin',2),('Haar',m),('Haar',m//2)]:
                yield add(kind,m,k,v)

if __name__=='__main__':
    par = argparse.ArgumentParser()
    par.add_argument('--workers',type=int,default=3)
    args = par.parse_args()
    with mp.Pool(args.workers) as pool:
        results = list(pool.imap(run,jobs()))
    with open(DATA/'sweep.csv','w') as f:
        w = csv.DictWriter(f,fieldnames=list(results[0]))
        w.writeheader()
        w.writerows(results)
    print('cases',len(results),'min gap',min(results,key=lambda x:x['gap']))
    print('min ratio',min(results,key=lambda x:x['ratio']))
    print('largest residual',max(row['residual'] for row in results))
    print('sparse',sum(row['support']<1<<row['measured'] for row in results))
    print('unreachable',sum(row['unreachable']>0 for row in results))
