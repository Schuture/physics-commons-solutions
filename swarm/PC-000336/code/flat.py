"""Stress checks for the constant-core argument. Not a gap certificate."""
import math
import itertools
import numpy as np

rng = np.random.default_rng(1374)
print("Scalar Herglotz tests at complex interpolation points")
for m in (1, 2):
    n = m * 12
    r = 0.05
    d = rng.uniform(.05,.14,n)
    if m == 2:
        d[:12] += r * .35
    Z = rng.normal(size=(n,n)) + 1j*rng.normal(size=(n,n))
    L = 1.5*(Z+Z.T.conj())
    u = Z[0]/np.linalg.norm(Z[0])
    def solve(t):
        return np.linalg.inv(np.diag(1/(d+r*t))-L)
    for z in [1j, .2+.001j, 1.2+.7j, -4+.001j]:
        B = solve(z)
        assert np.linalg.eigvalsh((B-B.T.conj())/(2j)).min() > 0
        assert np.linalg.norm(B,2) <= np.max(abs(d+r*z))**2/(r*z.imag)
    xs = np.arange(.5,4096)/4096
    entries = np.array([u.conj() @ solve(t) @ u for t in xs])
    for s in (.75,.875):
        lhs = np.mean(abs(entries)**s)
        rhs = 2*math.pi*abs(u.conj() @ solve(1j) @ u)**s/math.cos(math.pi*s/2)
        print("sites s lhs rhs",m,s,lhs,rhs)
        assert lhs <= rhs <= 1000/r
    # number of crossings via sorted threshold roots of a finite matrix
    R = np.linalg.inv(L) - np.diag(d)
    roots = np.linalg.eigvalsh(R)/r
    num = np.count_nonzero((roots>0)&(roots<1))
    def inertia(t):
        return np.count_nonzero(np.linalg.eigvalsh(np.diag(1/(d+r*t))-L)<0)
    assert num == inertia(1)-inertia(0) <= np.count_nonzero(np.linalg.eigvalsh(L)>=1)
    print("crossings",num)
print("Shell counts for an auxiliary unit cube")
for f in (27.35,120.7,500.23):
    c,r=1.012,.125
    lo,hi=f*np.sqrt([c,c+r])
    a=np.arange(-math.ceil(hi),math.ceil(hi)+1)**2
    counts = np.bincount((a[:,None]+a).ravel())
    sums = np.cumsum(counts)
    cap = lambda x: np.where(x<0,0,sums[np.maximum(0,x).astype(int)])
    shell = 2*(cap(np.ceil(hi**2-a)-1)-cap(np.floor(lo**2-a))).sum()
    lower = (8*np.pi/3)*((hi-1)**3-(lo+1)**3)
    volume = (8*np.pi/3)*(hi**3-lo**3)
    cost = 18*(1+4*f)**2
    print(f,shell,volume,lower, "fraction after constraints", (shell-cost)/volume)
    assert shell >= lower > volume-500*f**2
# curl of sin^4(pi x) sin^4(pi y) sin^4(pi z) exp(2pi i k x) e_z
# Harmonics n=k e_x + {-2,...,2}^3. Vanishing value and derivative.
f = 120.7
q=np.array(list(itertools.product(range(-2,3),repeat=3)))
p = q+[125,0,0]
E = np.cross(p,[0,0,1]) * np.prod(np.array([1,-4,6,-4,1])[q+2],axis=1)[:,None]
a = np.sum(p**2,axis=1)/f**2-c
assert a.min()>0 and a.max()<r
for k in range(3):
    for factor in [np.ones(len(E),int),p[:,k]]:
        assert not (E*factor[:,None]).reshape(5,5,5,3).sum(axis=k).any()
H = -np.cross(p,E)/f
J = np.cross(p,H)/f-c*E
print("residual", np.max(abs(J-a[:,None]*E)), "crossing ratio",r*np.sum(J*E)/np.sum(J**2))
assert np.max(abs(J-a[:,None]*E)) < 1.e-9 and r*np.sum(J*E)>np.sum(J**2)
for n in (10000,100000,2000000):
    for M in (1,2,20000000):
        lk = math.floor(n/(40*M+1))
        s = .75
        dA = 2**100*float(n)**10
        fw_log = n+28+lk+math.log2(dA)
        cost=1.e3*6*(1+6.e5*n**2)**3*n*300**2*2*n/dA
        assert cost < 1/n**2 and fw_log <= 2*n
        assert math.log2(.006/n**2)*n < -2*n-2*math.log2(n)-10
        # log Lambda using d A /8 loss and AF <= U^2
        LL = 20*n - dA/8
        assert LL < -1 and lk<=n/41
        assert (4*math.pi*s/64)*(3*.99-1)>.125
        print("n M logK log(AF approx) CB4 logLambda(upper)",n,M,lk,fw_log,cost,LL)

