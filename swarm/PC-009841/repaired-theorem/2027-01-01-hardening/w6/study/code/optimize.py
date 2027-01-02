"""Unitary optimization. Smoothed objective for search only. The selected
m=8,nu=2,k=2,4,8 circuits are certified independently by certify.py."""
from optics import *
from scipy.optimize import minimize
import multiprocessing as mp
import json
import argparse
from time import perf_counter

def chart(v):
    s = int(np.sqrt(v.size))
    z = v.reshape((s,s))
    return .5j*(z+z.T)-.5*(z-z.T)

def value_grad(u, k, nu, eta):
    m = len(u)
    b = pair(u[:,:k],nu)
    raw = mass(b)
    p = (1-eta)*raw + eta/(2**m)
    assert np.min(p)>0
    gap,res,v = spectrum(p,tol=5.e-11,vector=True)
    assert res<5.e-9
    h = proposal(m)
    f = v / np.sqrt(p)
    z = (h @ (p*f))/(h @ p)
    # d gap / d raw, with p proportional to the original probabilities
    dp = (1-eta)*((h@(z*z)) - (1-gap)*f*f)
    # transpose of Mobius transformation and forward zeta
    cont = raw.copy()
    for i in range(m):
        x = dp.reshape(-1,2,2**i)
        x[:,0,:] -= x[:,1,:]
        x = cont.reshape(-1,2,2**i)
        x[:,1,:] += x[:,0,:]
    t = masks(m)
    bs = b[None,:,:] * t[:,:,None] * t[:,None,:]
    gg = bs @ np.linalg.inv(np.eye(m)-bs.conj().transpose(0,2,1)@bs)
    gb = np.einsum('a,aij->ij',dp*cont,gg)
    gu = np.zeros_like(u)
    gu[:,:k] = np.sqrt(nu/(nu+1))*(gb+gb.T)@u[:,:k].conj()
    return gap,gu

def fun(v,u0,k,nu,eta):
    x = chart(v)
    u = linalg.expm(x)@u0
    gap,g = value_grad(u,k,nu,eta)
    z = -1j*linalg.expm_frechet(x.conj().T,g@u0.conj().T,compute_expm=False)
    jac = .5*(z.real+z.real.T+z.imag-z.imag.T)
    return gap,jac.ravel()

def gradient_check():
    r = np.random.default_rng(132456)
    diffs = []
    for m,k in [(4,2),(8,2),(8,4),(8,8),(10,6)]:
        u = frame(m,m,r)
        v = r.normal(size=m*m)/m
        d = r.normal(size=m*m)/m
        h = 1e-5
        args = (u,k,2.,1e-8)
        val = fun(v,*args)[1]@d
        fd = (fun(v+h*d,*args)[0]-fun(v-h*d,*args)[0])/(2*h)
        diffs.append(float(abs(val-fd)))
    assert max(diffs)<1e-7
    return diffs

def search(tup):
    m,k,nu,seed,nit,eta = tup
    r = np.random.default_rng(seed)
    u0 = frame(m,m,r)
    start_val = spectrum(mass(pair(u0[:,:k],nu)))[0]
    opt = minimize(fun,np.zeros(m*m),args=(u0,k,nu,eta),jac=True,method='L-BFGS-B',
                   options=dict(maxiter=nit,ftol=5e-15,gtol=1e-9,maxls=30))
    u = linalg.expm(chart(opt.x))@u0
    # Finite-precision search diagnostics, not an acceptance test on the true gap.
    return dict(seed=seed,smoothed=float(opt.fun),initial=start_val,
                steps=int(opt.nit),evals=int(opt.nfev),message=str(opt.message),
                gradinf=float(np.max(np.abs(opt.jac)))),u

def tasks(extended,starts):
    if extended:
        for m in [6,8,10,12]:
            for k in [1,2,m//2,m-1,m]:
                for nu in [.2,2.,12.]:
                    for j in range(starts):
                        yield m,k,nu,644000000+1000000*m+10000*k+100*j+int(2*nu),120,1e-8
    else:
        for k in [2,4,8]:
            for j in range(starts):
                yield 8,k,2.,1618000+10000*k+j,250,1e-9

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--workers',type=int,default=4)
    parser.add_argument('--starts',type=int,default=32)
    parser.add_argument('--extended',action='store_true')
    args = parser.parse_args()
    tasklist = list(tasks(args.extended,args.starts))
    print('gradient error',gradient_check(),flush=True)
    t0 = perf_counter()
    with mp.Pool(args.workers) as pool:
        raw = []
        for j,res in enumerate(pool.imap(search,tasklist)):
            raw.append(res)
            if (j+1)%args.starts == 0:
                print('group',tasklist[j][:3],round(perf_counter()-t0,2),flush=True)
    print('search',perf_counter()-t0,flush=True)
    final = []; circuits = []
    for i in range(0,len(tasklist),args.starts):
        m,k,nu,_,nit,eta = tasklist[i]
        rows = raw[i:i+args.starts]
        winner,u = min(rows,key=lambda z:z[0]['smoothed'])
        b = pair(u[:,:k],nu)
        # Exact QR of binary inputs can be tested separately. For summary
        # diagnostics recompute with a high-precision complex determinant.
        for digits in (80,160,320):
            try:
                p = mass_mp(b,dps=digits)
                break
            except AssertionError:
                if digits==320:
                    raise
        assert p.min()>0
        gap,err = spectrum(p,dense=m<=8)
        g = dict(m=m,k=k,nu=nu,eta=eta,nit=nit,selected=winner,ns=args.starts,digits=digits,
                 gap=gap,residual=err,min_p=float(p.min()),draft=float(bounds(m,nu)[0]),
                 improved=float(bounds(m,nu)[1]),unitarity=float(linalg.norm(u.conj().T@u-np.eye(m))))
        assert err<1e-9 and g['unitarity']<5e-11
        assert gap>g['improved']>g['draft']
        print(m,k,nu,winner['seed'],gap,winner['smoothed'],g['min_p'],flush=True)
        g['all'] = [r for r,u0 in rows]
        final.append(g)
        if not args.extended:
            from certify import qr_spec
            circuits.append(dict(case='LBFGS', k=k, qr=qr_spec(u)))
    if not args.extended:
        (DATA/'optimized_qr.json').write_text(json.dumps(circuits,indent=1)+'\n')
    suf = '_extended' if args.extended else ''
    (DATA/f'optim{suf}.json').write_text(json.dumps(final,indent=1)+'\n')

if __name__=='__main__':
    main()
