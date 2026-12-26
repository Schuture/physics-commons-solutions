"""Random small matrices for the dimension-free estimates. No bounds are certified."""
from spin import *
from scipy.integrate import quad
from scipy.linalg import block_diag, eigvalsh

rng=np.random.default_rng(31061)

def fn(x,f):
    a,v=np.linalg.eigh((x+x.T.conj())/2)
    return (v*f(a))@v.conj().T

def sqrt(x):
    return fn(x,lambda w:np.maximum(w,0)**.5)

def invsqrt(x):
    return fn(x,lambda w:np.maximum(w,1e-15)**(-.5))

def pos(x):
    return fn(x,lambda w:np.maximum(w,0))

def log(x):
    return fn(x,np.log)

def dm(d):
    x=randmat(rng,d,2*d)
    t=x@x.conj().T
    return t/t.trace()

def pr(a):
    return np.maximum(np.linalg.eigvalsh(a),0).sum()

def E(p,q,r):
    return pr(p-r*q)

def marg(p,m,n):
    w=p.reshape(m,n,m,n)
    return w.trace(axis1=1,axis2=3), w.trace(axis1=0,axis2=2)

def mi(p,m,n):
    a,b=marg(p,m,n)
    return ent(a)+ent(b)-ent(p)

def clip(a,s,t):
    return sqrt(a) @ invsqrt(a+s/t)

stats={}
def test(s,x,y):
    assert x<=y+2e-9,(s,x,y)
    stats[s]=max(stats.get(s,0.),float(x/(y+1e-10)))

ferr=0
herr=0
for it in range(16):
    m,n=3,2
    p=dm(m*n)
    a,b=marg(p,m,n)
    q=np.kron(a,b)
    exact=np.trace(p@(log(p)-log(q))).real
    assert abs(exact-mi(p,m,n))<1e-10
    breaks=np.abs(np.log(eigvalsh(p,q)))
    val=quad(lambda x:E(p,q,np.exp(x))+np.exp(-x)*E(q,p,np.exp(x)),
             0,max(breaks)+.01,epsabs=2e-10,epsrel=2e-10,points=breaks)[0]
    ferr=max(ferr,abs(exact-val))
    def hess(u):
        eig=eigvalsh(p-q,q+u*np.eye(len(q)))
        return np.sum(eig-np.log1p(eig))
    u=.011
    v=eigvalsh(p-q,q+u*np.eye(len(q)))
    for x in (.01,.05,.23,.48,.95):
        for sig in (-1,1):
            control=np.linalg.eigvalsh(sig*(p-q)-x*q)
            assert (sig*v>x).sum()==(control>x*u).sum()
    herr=max(herr,abs(quad(hess,0,np.inf,epsabs=2.e-11,epsrel=2.e-11)[0]-exact))
    s,t=dm(m),dm(n)
    z=1.5
    for a0,s0 in ((a,s),(b,t)):
        C=clip(a0,s0,z)
        test("clipping norm",opnorm(C),1.)
        test("clipping cost",np.linalg.norm((np.eye(len(a0))-C)@sqrt(a0))**2,1/z)
        test("clipping operator order",pr(C@s0@C.conj().T-z*a0),0.)
    M=opnorm(invsqrt(np.kron(s,t))@p@invsqrt(np.kron(s,t)))
    test("hockey stick estimate",E(p,q,M*z*z),4*z**(-.5))
    C=np.kron(clip(a,s,z),clip(b,t,z))
    test("joint clipping",trnorm(p-C@p@C.conj().T),4*z**(-.5))
    for K in [1,2,4,7]:
        d=E(p,q,K)
        R=K*q+pos(p-K*q)
        X=sqrt(p)
        Y=sqrt(K*q)@invsqrt(R)@X
        test("truncated purification error",np.linalg.norm(X-Y)**2,d)
        test("filter norm",opnorm(invsqrt(q)@Y),np.sqrt(K))
        test("trace after truncation",trnorm(p-Y@Y.conj().T),3*np.sqrt(d))
    test("square-root purification",np.linalg.norm(sqrt(q)-sqrt(p))**2,trnorm(p-q))
assert ferr<1e-7
assert herr<1e-7
print('largest integrated Hessian discrepancy',f'{herr:.3g}')
print('largest Frenkel integral discrepancy',f'{ferr:.3g}')
# Small explicitly signed product sums, including a trace-one state perturbation.
for count in [1,2,5,10]:
    for it in range(10):
        m,n=3,4
        xs=[randmat(rng,m,m) for i in range(count)]
        ys=[randmat(rng,n,n) for i in range(count)]
        w=sum(np.kron(x,y) for x,y in zip(xs,ys))
        norm=sum(trnorm(x)*trnorm(y) for x,y in zip(xs,ys))
        test('product expansion',trnorm(w),norm)
        weights=np.sqrt([trnorm(x)*trnorm(y) for x,y in zip(xs,ys)])
        def cover(ms):
            return sum(o*(sqrt(x@x.conj().T)+sqrt(x.conj().T@x))/(2*trnorm(x)) for o,x in zip(weights,ms))
        test('tensor order bound',pr((w+w.conj().T)/2-2*np.kron(cover(xs),cover(ys))),0)
        # The Frobenius orthogonal contraction tests form a finite subset
        # of the product-test unit balls. Auerbach is tested using a diagonal
        # family with disjoint supports in a separate example below.
        for x,y in zip(xs,ys):
            for u in (x,y):
                s=(sqrt(u@u.conj().T)+sqrt(u.conj().T@u))/2
                test('polar majorant',pr((u+u.conj().T)/2-s),0.)
    # Complex Auerbach basis of diagonal units for the trace norm.
    ys=[randmat(rng,4,4) for i in range(count)]
    w=block_diag(*ys)
    test('rank times product tests',trnorm(w),count*max(map(trnorm,ys)))
# State of length 4 inside an 8-site ring, gaps one site at either end.
n=8
psi=ground(n)[1]
B=[1,2]
D=[4,5,6,7]
rho=reduce(psi,n,B+D)
m=2**len(B)
k=2**len(D)
I=mi(rho,m,k)
z=(bits(n)-.5)@np.array([.5,1,1,.5,0,0,0,0])
for M in (3,7,23,61):
    vv=np.exp(2j*np.pi*z[:,None]*np.arange(M)/M)*psi[:,None]/np.sqrt(M)
    tw=sum(reduce(x,n,B+D) for x in vv.T)
    h=ent(vv.conj().T@vv)
    test('information loss vs ensemble',I-mi(tw,m,k),h)
    speed=2*np.pi*np.linalg.norm(z*psi)
    test('entropy vs speed',h,1+np.log(4+4*speed))
    pc=np.linalg.eigvalsh(vv.conj().T@vv)[::-1]
    for r in range(1,M):
        test('curve rank tail',pc[r:].sum(),(speed/r)**2)
    print(f'angles={M:2}  I={I:.8f}  I_tw={mi(tw,m,k):.8f}  ensemble={h:.8f}')
print('largest observed LHS/RHS (zero on exact order tests to tolerance)')
for key in sorted(stats):
    print(f'{key:32}{stats[key]:.7f}')
print('PASS')
