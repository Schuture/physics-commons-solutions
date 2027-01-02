"""Follow-up unsmoothed search at low brightness. Independent rank-one
containment formula and 105-decimal-digit differences. No floor on masses.
"""
from optics import *
from decimal import Decimal as D, localcontext
from scipy.optimize import minimize
import json
import multiprocessing as mp

def prob(x):
    m = len(x)
    # Work with the relative intensities, then exact decimal renormalization.
    ww = [D(float(y)) for y in np.exp(x)]
    total = sum(ww)
    w = [v/total for v in ww]
    s = [D(0)]
    for v in w: s += [c+v for c in s]
    f = [1/(1+(1-t*t)/5).sqrt() for t in s]
    deriv = [t*v**3/5 for t,v in zip(s,f)]
    p = f[:]
    for i in range(m):
        j = 1<<i
        for k in range(len(p)):
            if k & j: p[k] -= p[k-j]
    assert min(p)>D('1e-90')
    return w,p,deriv

def objective(x):
    m = len(x)
    with localcontext() as ctx:
        ctx.prec = 105
        w,p,deriv = prob(x)
        p = np.array([float(t) for t in p])
        gap,err,v = spectrum(p,tol=2e-12,vector=True)
        assert err<1e-10
        h = proposal(m)
        f = v/np.sqrt(p)
        z = (h@(p*f))/(h@p)
        df = [D(float(y)) for y in h@(z*z)-(1-gap)*f*f]
        for i in range(m):
            j = 1<<i
            for k in range(len(df)):
                if k & j: df[k-j] -= df[k]
        df = [a*b for a,b in zip(df,deriv)]
        grad = [sum(df[k] for k in range(1<<m) if k>>i&1) for i in range(m)]
        mean = sum(a*b for a,b in zip(grad,w))
        return gap,np.array([float((t-mean)*a) for t,a in zip(grad,w)])

def optimize(pair):
    m,j = pair
    seed = 13300+m*100+j
    r = np.random.default_rng(seed)
    x = r.uniform(-1,1,size=m)
    d = r.normal(size=m)
    y,grad = objective(x)
    step = 1e-4
    err = abs((objective(x+step*d)[0]-objective(x-step*d)[0])/(2*step)-grad@d)
    assert err<1e-6
    res = minimize(objective,x,method='L-BFGS-B',jac=True,bounds=[(-2,2)]*m,
                    options=dict(gtol=1e-10,ftol=1e-13,maxiter=100))
    return dict(m=m,seed=seed,initial=y,fd_error=float(err),final=float(res.fun),nit=res.nit,
                  weight=(np.exp(res.x)/np.sum(np.exp(res.x))).tolist())

if __name__=='__main__':
    with mp.Pool(3) as pool:
        out = pool.map(optimize,[(m,j) for m in [8,10,12] for j in range(12)])
    base = []
    for m in [8,10,12]:
        x = objective(np.zeros(m))[0]
        y = min(z['final'] for z in out if z['m']==m)
        print(m,'uniform',x,'best from random starts',y)
        base.append([m,x,y])
    (DATA/'rankone.json').write_text(json.dumps(dict(summary=base,results=out),indent=1)+'\n')
