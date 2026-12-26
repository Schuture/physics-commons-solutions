"""Numerical checks of geometry, spectral bounds and positive-effect reflection."""
from spin import *
from scipy.linalg import eigh

rng = np.random.default_rng(61225)
print('n    E/n             S(half)       gap   B   I(B:D)   I(gaps)   entropy difference')
for n in range(4,18,2):
    e,v = ground(n)
    ss = [ent(reduce(v,n,range(i))) for i in range(n//2+1)]
    ss = np.array(ss+ss[-2::-1])
    assert np.max(np.diff(ss,2)) < 1e-10
    assert abs(ss[1]-np.log(2))<1e-12
    r = max(1,n//6)
    a = n//2-r
    sg = ent(reduce(v,n,[*range(r),*range(r+a,2*r+a)]))
    ibd, ig = ss[a]+ss[a+2*r]-sg, 2*ss[r]-sg
    assert min(ibd,ig)>-1e-10
    assert abs(ibd-ig-(ss[a]+ss[a+2*r]-2*ss[r]))<1e-10
    print(f'{n:2} {e/n:15.11f}  {ss[n//2]:11.8f}  {r:4} {a:3}  {ibd:.7f} {ig:.7f}   {ibd-ig:.7f}')

@lru_cache(None)
def rows(n):
    t=T(n)
    w, u=eigh(t)
    psi=ground(n)[1]*marshall(n)
    assert abs(u[:,-1]@psi)>1-1e-10
    assert abs(w[0])<w[-1]
    d=-np.log(np.abs(w[:-1]/w[-1]).max())
    return t/w[-1], psi, np.log(w[-1])+n*np.log(2),d

print('N  N(log Lambda-N f)  N gap_D   N gap_H/v   max Julia violation   max detour excess')
for n in (4,6,8):
    u, v, f, gap = rows(n)
    g=marshall(n)
    h=H(n).toarray()*g[:,None]*g[None,:]
    r=1e-6
    dh=T(n,0).T @ ((T(n,r)-T(n,-r))/(2*r))
    assert opnorm(h+dh/2+n/4*np.eye(len(h)))<1e-8
    z=.5+(.01/n)*np.exp(.57j)
    t=T(n,z)
    t0=T(n)
    assert opnorm(t@t.conj().T-t.conj().T@t)<1e-10
    assert opnorm(h@t-t@h)<1e-10
    assert opnorm(t.T-T(n,1-z))<1e-10
    lam=v@t@v
    assert abs(lam)>=(2-np.exp(.02))*(v@t0@v)
    assert (np.abs(t)-np.exp(.02)*t0).max()<1e-12
    for m in (2,4,6,8):
        lhs = np.sum(np.linalg.svd(t/lam,compute_uv=False)**m)
        rhs = np.trace(np.linalg.matrix_power(u,m))*(np.exp(.02)/(2-np.exp(.02)))**m
        assert lhs<=rhs+1e-10
        assert abs(np.trace(np.linalg.matrix_power(t0,m))-np.trace(np.linalg.matrix_power(T(m),n)))<1e-7
    _,q=eigh(h+.3121*u)
    en=(q.T@h@q).diagonal()
    en=en-en.min()
    ev=(q.T@u@q).diagonal()
    julia=V*(1-abs(ev))/(1+abs(ev))-en
    assert julia.max()<=1e-10
    print(f'{n:2} {n*(f-n*F):14.8f} {n*gap:11.8f} {n*sorted(en)[1]/V:11.8f}    {julia.max():.2g}          {lhs/rhs-1:.3g}')

def pos_norm(p):
    return np.linalg.eigvalsh(p)[-1]

print('N m s  pressure/gap   max ratios for RP, positivity, gap approximation')
for n,m in [(6,4),(8,6)]:
    a=m//2
    un,vn,fn,gn=rows(n)
    um,vm,fm,gm=rows(m)
    fk=rows(2*n-m)[2]
    delta=fm+fk-2*fn
    assert delta>=-1e-11 and 2*delta<gm
    # Mirror and spin reversal. Works for arbitrary complex positive contractions.
    rev=(bits(a)[:,::-1]@(1<<np.arange(a-1,-1,-1))) ^ ((1<<a)-1)
    for s in (1,3,8):
        xn=np.linalg.matrix_power(un,s)
        xm=np.linalg.matrix_power(um,s)
        ratios=[]
        for j in range(15):
            x=randmat(rng,1<<a, (1<<a) if j%2 else 1)
            y=x@x.conj().T
            y/=pos_norm(y)
            yn=np.kron(y,np.eye(1<<(n-a)))
            ym=np.kron(y,np.eye(1<<a))
            em=vm@ym@vm
            z=np.kron(y,y.conj()[np.ix_(rev,rev)])
            p=pos_norm(xn@yn@xn)**2*np.exp(-2*s*delta)
            q=pos_norm(xm@z@xm)
            r=pos_norm(xm@ym@xm)
            b=em.real+3*np.exp(-gm*s)
            assert p<=q+1e-11 and q<=r+1e-11 and r<=b+1e-11
            ratios.append((p/q,q/r,r/b))
        print(n,m,s, f' {2*delta/gm:.6f}', '  ', ' '.join(f'{z:.7f}' for z in np.max(ratios,axis=0)))
print('PASS')
