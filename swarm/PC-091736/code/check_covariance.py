"""Independent numerical checks of correlated path averages and grid bounds.
Uses the full cross kernel of the four gap increments and its characteristic
function. No simulation or use of supplied optical routines.
"""
from mpmath import mp
from itertools import product
from random import Random

mp.dps = 110
a = mp.mpf(5)/3
K = a*(a-1)
z = mp.mpf(".1")
s,t = mp.mpf(".01"),mp.mpf(".025")
B = mp.sinc(z)*mp.sinc(z/2)**2
M = mp.sinc(z)**2
# Each row gives charges on (gap1,gap2) for one station. Integrate
# slot differences into cumulative charges on the two increments.
def charges(x,y):
    return mp.matrix([[sum((l==c)-(r==c) for l,r in zip(x[i:],y[i:]))
                      for i in (1,2)] for c in range(3)])

def modes(tri):
    # Fully complex Fourier expansion. Pair visibility divided out.
    if not tri:
        q=charges((0,1,2),(1,0,2))
        return [(mp.mpf("0.5"),q),(mp.mpf("0.5"),-q)]
    result = []
    for x,sx in [((0,1,2),1),((1,0,2),-1)]:
        for y,sy in [((1,2,0),1),((2,1,0),-1)]:
            w = sx*sy*mp.fprod(mp.sinc((i-j)*z/2) for i,j in zip(x,y))
            q=charges(x,y)
            result.extend([(w/(27*mp.j),q),(-w/(27*mp.j),-q)])
    return result

def covariance_grid(points,exponent=a):
    cov = mp.matrix(len(points)-1)
    for i,j in product(range(cov.rows),repeat=2):
        cov[i,j]=-mp.fsum((-1)**(p+q)*abs(points[i+p]-points[j+q])**exponent
                           for p,q in product(range(2),repeat=2))
    return cov

def cross(shift,h,l,groups):
    times = [mp.zero,h*s,h*(s+t),shift,shift+l*s,shift+l*(s+t)]
    C = covariance_grid(times)[:2,3:]
    total = []
    for group in groups:
        # Use exp(-q B q') - 1 for compensated exponentials.
        total.append(mp.fsum(c*d*mp.expm1(-mp.fdot(Q*C,P))
                             for (c,Q),(d,P) in product(group,repeat=2)).real)
    return mp.matrix(total)

def long_lag():
    modesets = [modes(False),modes(True)]
    weights = mp.lu_solve(mp.matrix([[h**p for h in range(1,5)] for p in range(4)]),
                          mp.matrix([1,0,0,0]))
    print('lag, unfiltered times lag^(2/3),^(1/3), both filtered times lag^(4/3)')
    for r in (2,4,6,8,10):
        lag=mp.mpf(10)**r
        box = [[cross(lag,i+1,j+1,modesets) for j in range(4)] for i in range(4)]
        filtered = [(weights.T*mp.matrix([[cell[k] for cell in row] for row in box])*weights)[0]
                    for k in (0,1)]
        x = mp.root(lag,3)
        raw = [x**(2-i)*box[0][0][i] for i in (0,1)]
        print(mp.nstr([lag,*raw,*(v*x**4 for v in filtered)],14))
    coeff=[2*K**2*s**4,2*K*(2*(B-M)*(s+2*t)/27)**2]
    print('predicted',mp.nstr(coeff,14))
    assert max(abs(x/y-1) for x,y in zip(raw,coeff)) < mp.mpf('1e-6')

def irregular():
    rng = Random(1241)
    for alpha in (1,a):
        for n in (6,15,40):
            least = mp.inf
            for rep in range(5):
                gaps = [mp.mpf(10)**rng.randint(-18,3) for _ in range(n)]
                pts = [mp.zero]
                for v in gaps:
                    pts.append(pts[-1]+v)
                D = mp.diag([1/mp.sqrt(2*g**alpha) for g in gaps])
                G = D*covariance_grid(pts,alpha)*D
                least = min(least,min(mp.eigsy(G,eigvals_only=True)))
            print("random grids: alpha, n, min normalized eigenvalue",mp.nstr([alpha,n,least],14))
            assert least>0
if __name__ == '__main__':
    long_lag()
    irregular()
